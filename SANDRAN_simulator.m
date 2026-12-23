% =====================================================================
%  SANDRAN: System-level ANalysis and Design of Radio Access Network
%  ---------------------------------------------------------------------
%  Traffic-aware RB scheduling, FR1, UMa channel (3GPP TR 38.901), generic
%  ground UEs (1.5 m). Built on the original latency-aware uplink core
%  (Simulator_withLatency.m), extended with:
%    * Monte Carlo over Niter random network realisations;
%    * SINR (inter-cell interference, frequency reuse 1) instead of SNR;
%    * JOINT uplink + downlink, simulated together every drop:
%        - FDD : a snapshot of UL and DL on their own sub-bands (full time);
%        - TDD : a snapshot over a frame, DL/UL sharing the slots in time.
%
%  For each Monte Carlo iteration the script sweeps, via combinations(),
%  every mix of the SWEPT parameters:
%        scheduling {RR, BestCQI, MaxT, PF} x user density x BLER target
%        x Tx-power x requested rate (UL and DL)
%  while the FIXED parameters (duplex, RB/time split, numerology, ISD,
%  Lscenario, ...) stay constant.
%
%  Uplink   (UE -> BS): UE transmits; interference from the UEs of the
%                       neighbouring cells (one average interferer/cell).
%  Downlink (BS -> UE): BS transmits; interference from the neighbouring
%                       BSs (all on, reuse-1 worst case).
%  Path loss is reciprocal, so the same channel feeds both directions.
%
%  Fading: path loss + shadowing give the per-UE MEAN channel; on top of it
%  one Rayleigh fast-fading sample is drawn per drop (fastFading), exactly as
%  the traffic demand is one Poisson sample around its mean. Link adaptation
%  and throughput use the instantaneous channel; PF uses the ratio between
%  the instantaneous rate and the mean rate (meanRate) as its metric. With
%  fastFading = false the channel is the mean one and PF collapses onto RR,
%  which is the pre-fading behaviour of the simulator.
%
%  ---------------------------------------------------------------------
%  ENERGY MODULE
%  ---------------------------------------------------------------------
%  The radio core is unchanged. Blocks marked "ENERGY" add a base-station
%  energy model on top of it (3GPP TR 38.864, Category 1, Set 1, relative
%  power units). The model only reads the scheduler output (RBs per cell),
%  so it never changes the radio results. Four configurations are compared
%  on exactly the same traffic and channel:
%    baseline : no energy saving, every slot active;
%    TDA      : time-domain adaptation, data packed into fewer slots and
%               micro sleep in the others (the SSB is still sent every 20 ms);
%    PDA      : power-domain adaptation, lowest BS power that keeps the DL
%               throughput and outage within a tolerance (chosen after the run);
%    TDA+PDA  : both.
%  Run settings are in "ENERGY: run settings" below. The results of every
%  run are saved in the folder figure/ for post-processing.
% =====================================================================

clear; clc;
close all;
scriptDir = fileparts(mfilename('fullpath'));
outputDir = fullfile(scriptDir,'figure');
if ~isfolder(outputDir), mkdir(outputDir); end
load(fullfile(scriptDir,'BLERcurves5G.mat'));     % BLER-vs-SINR curves, one cell per MCS
%% =====================================================================
%  FIXED PARAMETERS (constant across the whole campaign)
%  =====================================================================
Niter      = 100;             % number of Monte Carlo iterations
Lscenario  = 3e3;               % [m]  square scenario side
ISD        = 500;               % [m]  inter-site distance
areaKm2    = (Lscenario/1e3)^2; % scenario area [km^2], for user density

% --- Duplexing (fixed: chosen once for the whole campaign) ---
duplex     = 'TDD';             % 'FDD' or 'TDD'
fddFracDL  = 0.70;              % FDD: fraction of BANDWIDTH given to DL (rest to UL)
tddFracDL  = 0.50;              % TDD: fraction of SLOTS given to DL (rest to UL)

% --- Numerology / radio resources (FR1) ---
mu                 = 1;                                 % SCS index: 0, 1, 2
Ttti               = 1e-3 / 2^mu;                       % [s] slot/TTI duration
numREperTTI        = 14;                                % OFDM symbols per slot
numSubcarrierPerRB = 12;
fc                 = 3.7;                               % [GHz] carrier frequency
bandwidth          = 100;                               % [MHz] system bandwidth
Kfull              = round(100*(bandwidth/20)/(2^mu));  % RBs across the full band
NoiseSpectralDensity = -174;                            % [dBm/Hz] Source: 7470561
NoiseFigure_BS = 7;                                     % [dB] receiver noise figure at the BS (UL Rx)
NoiseFigure_UE = 9;                                     % [dB] receiver noise figure at the UE (DL Rx)

% --- Traffic (per-UE demand) ---
PktSizeAvg      = 3e-3;      % [Mb/pkt] fixed packet size
% NB: the per-UE requested MEAN rate is SWEPT, INDEPENDENTLY for UL and DL
%     (RateUL_list / RateDL_list below). Packets arrive Poisson with
%     lambda = mean_rate / PktSizeAvg, so the mean requested data rate equals
%     the chosen threshold. Outage is then measured per direction against its
%     own requested rate.

% --- Toroidal wrap-around offsets (8 neighbouring tiles) for distance ---
Proj = Lscenario * [ 0  1  0; 0 -1  0;  1  0  0; -1  0  0; ...
                     1  1  0; 1 -1  0; -1  1  0; -1 -1  0];

%% =====================================================================
%  CHANNEL MODEL  (3GPP TS 38.901, Table 7.4.1-1, UMa) -- ground UEs
%  =====================================================================
SFstd          = 4;                                         % [dB] shadow-fading std
ShadFad        = makedist('Normal','mu',0,'sigma',SFstd);
ShadFadNLOS    = makedist('Normal','mu',0,'sigma',6);
fastFading     = true;                                      % Rayleigh fast fading, one draw per drop.
%   true  : fading on top of path loss and shadowing.
%   false : static channel (path loss + shadowing only); PF then equals RR.
heightUEVar    = 0;                                         % [m] UE height range (0 = fixed height)
heightUEOffset = 1.5;                                       % [m] UE height (generic ground UE)
heightBS       = 25;                                        % [m] BS height
heightEff      = 1;                                         % [m] effective environment height
bsPositions    = HexGrid_V2([0 0], ISD, Lscenario, heightBS);
B              = size(bsPositions,1);                       % number of BSs/cells

%% =====================================================================
%  MCS TABLE  (3GPP TS 38.214, MCS index table 2 for PDSCH, Table 5.1.3.1-2)
%  =====================================================================
SEperRE = [0                                                               ... No connection
            0.2344 0.3770 0.6016 0.8770 1.1758                             ... Mod. order 2
            1.4766 1.6953 1.9141 2.1602 2.4063 2.5703                      ... Mod. order 4
            2.7305 3.0293 3.3223 3.6094 3.9023 4.2129 4.5234 4.8164 5.1152 ... Mod. order 6
            5.3320 5.5547 5.8906 6.2266 6.5703 6.9141 7.1602 7.4063        ... Mod. order 8
            ];                                                              % [b/RE] per MCS
MCSse = (SEperRE.*(numSubcarrierPerRB*numREperTTI)*1e-6)/Ttti;              % [Mbps/RB] per MCS
nMCS  = numel(MCSse);


%% =====================================================================
%  ENERGY: run settings
%  =====================================================================
samplingMode = 'crn';           % 'crn': all operating points of a realisation share the same
                                %        positions, channels and traffic (common random numbers)
                                % 'independent': redraw for every point, as the original code
powerSweep   = 'extended';      % 'extended': BS 0:10:50 and 55 dBm, UE fixed at 20 dBm
                                % 'original': 0:10:20 dBm, UE = BS (as in the SANDRAN paper)
pathLoss     = 'uma';           % 'uma': TR 38.901 UMa with LOS probability
                                % 'los': LOS branch only (as in the SANDRAN paper)
masterSeed   = 20261101;        % seed of the per-realisation random streams
maxWorkers   = 20;              % parallel workers (about 1 GB each), capped by the machine
NiterUE      = 20;              % realisations whose per-UE results are kept (for percentiles/CDFs)

% One-run overrides, so the runs need no edits of this file, e.g.
%   setenv('SANDRAN_DUPLEX','FDD'); SANDRAN_simulator
%   setenv('SANDRAN_TDDDL','0.7'); SANDRAN_simulator
%   setenv('SANDRAN_SAMPLING','independent'); setenv('SANDRAN_POWERSWEEP','original');
%   setenv('SANDRAN_PATHLOSS','los'); setenv('SANDRAN_DUPLEX','FDD'); SANDRAN_simulator
% Others: SANDRAN_NITER, SANDRAN_NITERUE, SANDRAN_WORKERS, SANDRAN_FASTFADING ('0'/'1').
% Each variable is cleared once read.
envNames = {'SANDRAN_SAMPLING','SANDRAN_POWERSWEEP','SANDRAN_PATHLOSS','SANDRAN_DUPLEX','SANDRAN_TDDDL', ...
            'SANDRAN_NITER','SANDRAN_NITERUE','SANDRAN_WORKERS','SANDRAN_FASTFADING'};
for k = 1:numel(envNames)
    v = getenv(envNames{k});
    if isempty(v); continue; end
    switch envNames{k}
        case 'SANDRAN_SAMPLING';   samplingMode = v;
        case 'SANDRAN_POWERSWEEP'; powerSweep   = v;
        case 'SANDRAN_PATHLOSS';   pathLoss     = v;
        case 'SANDRAN_DUPLEX';     duplex       = v;
        case 'SANDRAN_TDDDL';      tddFracDL    = str2double(v);
        case 'SANDRAN_NITER';      Niter        = str2double(v);
        case 'SANDRAN_NITERUE';    NiterUE      = str2double(v);
        case 'SANDRAN_WORKERS';    maxWorkers   = str2double(v);
        case 'SANDRAN_FASTFADING'; fastFading   = ~strcmp(v,'0');
    end
    setenv(envNames{k}, '');
end
NiterUE = min(NiterUE, Niter);
crn = strcmp(samplingMode,'crn');
assert(crn || strcmp(samplingMode,'independent'), 'samplingMode must be ''crn'' or ''independent''.');
assert(any(strcmp(pathLoss,{'uma','los'})), 'pathLoss must be ''uma'' or ''los''.');
fprintf('Run: %s sampling, %s power sweep, %s path loss, %s (DL share %.2f), Niter = %d, fast fading = %d\n', ...
    samplingMode, powerSweep, pathLoss, duplex, tddFracDL*strcmp(duplex,'TDD') + fddFracDL*strcmp(duplex,'FDD'), Niter, fastFading);

%% =====================================================================
%  ENERGY: BS power model (3GPP TR 38.864, Category 1, Set 1)
%  Sources: clause 5.1, Table 5.1-1 (reference configuration, 55 dBm),
%  Tables 5.1-2/5.1-3 (state powers), clause 5.1 scaling (A, eta).
%  =====================================================================
energy.P1      = 1;             % deep sleep (not used in the base module)
energy.P2      = 25;            % light sleep (not used in the base module)
energy.P3      = 55;            % micro sleep
energy.P4      = 280;           % active DL at the reference power
energy.P5      = 110;           % active UL
energy.A       = 0.4;           % antenna-dependent share of the DL dynamic power (TR baseline; optional 0.1, 0.7)
energy.Pstatic = energy.P3;     % static part of the DL power
energy.etaTwoValue = false;     % power efficiency eta = 1 (TR single-value option)
energy.sa      = 1;             % all antenna units active (no antenna model in SANDRAN)
energy.PrefdBm = 55;            % reference DL power of Set 1 [dBm] (Table 5.1-1)
energy.combine = 'once';        % FDD: DL + UL with the static part counted once
energy.ssbPeriod = 20e-3;       % [s] SSB periodicity assumed by UEs at initial access
energy.ssbBeams  = 1;           % one beam for an omni cell
energy.ssbRB     = 20;          % RBs of one SS/PBCH block (240 subcarriers)
Tobs   = Ttti;                  % [s] observation window of one snapshot = one slot
TobsMs = 1e3*Tobs;              % energy unit = relative power x ms (energy per slot)

pda.delta   = 0.05;             % PDA: max relative loss of mean DL user throughput
pda.epsilon = 0.01;             % PDA: max increase of DL outage (1 percentage point)
nBoot       = 2000;             % bootstrap resamples for the 95% intervals
%% =====================================================================
%  SWEPT PARAMETERS (re-evaluated for every value, every Monte Carlo iter)
%  =====================================================================
schedSet      = {'RR','BestCQI','MaxT','PF'};   % scheduler types
NuserDensity  = 10:5:40;                        % [UE/km^2] user density
BLERlist      = [1e-1 1e-4];                    % BLER targets
switch powerSweep                               % ENERGY: BS power sweep
    case 'original'                               % as in the SANDRAN paper
        PtxUL_list = 0:10:20;                     % [dBm] UE Tx power (UL)
        PtxDL_list = 0:10:20;                     % [dBm] BS Tx power (DL), paired with PtxUL
    case 'extended'                               % BS power down from the reference, UE fixed
        PtxDL_list = [0:10:50 55];                % 55 dBm is the reference power P_ref
        PtxUL_list = 20*ones(size(PtxDL_list));
    otherwise
        error('powerSweep must be ''original'' or ''extended''.');
end
RateUL_list   = [2.5 5:5:20];                   % [Mb/s] target mean requested rate per UE (UL)
RateDL_list   = [2.5 5 10:10:40];               % [Mb/s] target mean requested rate per UE (DL)
NuserList     = round(NuserDensity*areaKm2);    % actual #UEs per density level
nPtx          = numel(PtxUL_list);              % UL/DL power levels (paired)

% All combinations of (scheduler, density, BLER, Tx-power, rate_UL, rate_DL),
% by INDEX. Each row of List is one operating point, evaluated every iteration.
List = table2array(combinations(1:numel(schedSet), 1:numel(NuserList), ...
                                1:numel(BLERlist),  1:nPtx, ...
                                1:numel(RateUL_list), 1:numel(RateDL_list)));
L = size(List,1);

% MCS SINR thresholds, one row per BLER target (first MCS entry = -inf).
SNRth = -inf(numel(BLERlist), nMCS);
for bl = 1:numel(BLERlist)
    for m = 2:nMCS
        curve = BLERcurves{m-1};
        r = find(curve(:,2) <= BLERlist(bl), 1);
        if ~isempty(r); SNRth(bl,m) = round(curve(r,1),3); end
    end
end

%% =====================================================================
%  DUPLEXING RESOURCES (fixed): RBs, time fraction and noise per direction
%  =====================================================================
switch duplex
    case 'FDD'                                   % split the band, full time
        bwUL = (1-fddFracDL)*bandwidth;  bwDL = fddFracDL*bandwidth;
        K_UL = round(Kfull*bwUL/bandwidth);  K_DL = round(Kfull*bwDL/bandwidth);
        timeFracUL = 1;  timeFracDL = 1;
        noisePowerUL = NoiseSpectralDensity + 10*log10(bwUL*1e6) + NoiseFigure_BS;
        noisePowerDL = NoiseSpectralDensity + 10*log10(bwDL*1e6) + NoiseFigure_UE;
    case 'TDD'                                   % full band each, split the time
        K_UL = Kfull;  K_DL = Kfull;
        timeFracUL = 1-tddFracDL;  timeFracDL = tddFracDL;
        noisePowerUL = NoiseSpectralDensity + 10*log10(bandwidth*1e6) + NoiseFigure_BS;
        noisePowerDL = NoiseSpectralDensity + 10*log10(bandwidth*1e6) + NoiseFigure_UE;
    otherwise
        error('duplex must be ''FDD'' or ''TDD''.');
end
NlinUL = 10^(noisePowerUL/10);  NlinDL = 10^(noisePowerDL/10);   % [mW] noise

% ENERGY: SSB activity. At 30 kHz two SS/PBCH blocks fit in one slot (TS 38.213,
% case C), so the cell must be active in ceil(beams/2) slots every ssbPeriod.
energy.ssbSlotShare = ceil(energy.ssbBeams/2)*Ttti/energy.ssbPeriod;   % share of all slots
energy.ssbFreq      = energy.ssbRB/K_DL;                               % share of the DL band
energySelfTest(energy);
assert(all(PtxDL_list <= energy.PrefdBm), 'BS power above the reference power of the model.');

%% =====================================================================
%  CORE: Monte Carlo loop. Results stored per (iteration, operating point).
%  =====================================================================
% Per-UE results (UL & DL), kept for post-processing (CDFs, percentiles).
% No cells: the #UEs of operating point l depends only on List(l,2), so the
% per-UE vectors of all the L points are stacked into ONE column per
% iteration, whose length Ntot is the same for every iteration. Operating
% point l occupies rows off(l)+1 : off(l+1), so
%       results_thrUL(off(l)+1:off(l+1), :)   ->  numUsers x Niter
nUEl = NuserList(List(:,2)).';     % L x 1: #UEs of every operating point
off  = [0; cumsum(nUEl)];          % row offsets into the stacked columns
Ntot = off(end);                   % rows per iteration
% ENERGY: per-UE results are kept for the first NiterUE realisations only
% (enough for percentiles and CDFs); means use per-point sums of every realisation.
results_thrUL  = zeros(Ntot,NiterUE,'single');  results_thrDL  = zeros(Ntot,NiterUE,'single');
results_latUL  = zeros(Ntot,NiterUE,'single');  results_latDL  = zeros(Ntot,NiterUE,'single');
results_blerUL = zeros(Ntot,NiterUE,'single');  results_blerDL = zeros(Ntot,NiterUE,'single');

% Disabled results due to limited memory
% results_sinrUL   = zeros(Ntot,Niter,'single'); results_sinrDL   = zeros(Ntot,Niter,'single'); % Per-UE SINR
% results_rbUL     = zeros(Ntot,Niter,'single'); results_rbDL     = zeros(Ntot,Niter,'single'); % Per-UE allocated RBs: the quantity that actually separates the schedulers.
% results_outageUL = false(Ntot,Niter);          results_outageDL = false(Ntot,Niter);          % Per-UE outage flag: throughput below the UE's own (Poisson) demand

% ENERGY: extra per-UE results
results_demUL    = zeros(Ntot,NiterUE,'single');  results_demDL    = zeros(Ntot,NiterUE,'single'); % realised demand [Mb/s]
results_sinrUL   = zeros(Ntot,NiterUE,'single');  results_sinrDL   = zeros(Ntot,NiterUE,'single'); % instantaneous SINR [dB]
results_latTdaUL = zeros(Ntot,NiterUE,'single');  results_latTdaDL = zeros(Ntot,NiterUE,'single'); % latency with TDA [s]
results_inrDL    = zeros(Ntot,NiterUE,'single');  % DL interference-to-noise ratio at the reference power [dB]
ueStore          = cell(1,Niter);                 % per-UE buffers of the first NiterUE realisations

% ENERGY: per-cell RBs and per-(operating point, realisation) records
assert(max(K_UL,K_DL) <= 255, 'RBs per cell must fit in uint8.');
results_rbUL  = zeros(B,L,Niter,'uint8');  results_rbDL = zeros(B,L,Niter,'uint8');  % RBs per cell
E_base        = zeros(L,Niter);    % network energy, baseline           [rel. power x ms]
E_tda         = zeros(L,Niter);    % network energy, TDA                [rel. power x ms]
E_baseLoad    = zeros(L,Niter);    % load-dependent part of E_base      [rel. power x ms]
bitsUsefulDL  = zeros(L,Niter);    bitsUsefulUL  = zeros(L,Niter);   % delivered bits, capped at demand
bitsOfferedDL = zeros(L,Niter);    bitsOfferedUL = zeros(L,Niter);   % offered bits
nOutDL        = zeros(L,Niter);    nOutUL        = zeros(L,Niter);   % UEs below their demand
sumThrDL      = zeros(L,Niter);    sumThrUL      = zeros(L,Niter);   % sum of per-UE throughput [Mb/s]
sumLatDL      = zeros(L,Niter);    sumLatUL      = zeros(L,Niter);   % sum of latency over served UEs, baseline [s]
sumLatTdaDL   = zeros(L,Niter);    sumLatTdaUL   = zeros(L,Niter);   % sum of latency over served UEs, TDA [s]
nSrvDL        = zeros(L,Niter);    nSrvUL        = zeros(L,Niter);   % served UEs (CQI >= 1)

disp(strcat('Simulating [',duplex,'], Niter=',num2str(Niter),' (',string(datetime),') ...'));
maxUsers = max(NuserList);
nDens    = numel(NuserList);  nRUL = numel(RateUL_list);  nRDL = numel(RateDL_list);

% Monte Carlo iterations run in parallel: each iteration is independent and
% writes its own column of the result matrices (sliced by 'it'). Within an
% iteration the operating points share the same UE drop (common random
% numbers across the swept parameters).
% The swept lists and scenario constants are read-only and shared by every
% iteration (broadcast variables).
% ENERGY: limit the pool size (memory); a larger existing pool is replaced
pool = gcp('nocreate');
if ~isempty(pool) && pool.NumWorkers > maxWorkers; delete(pool); pool = []; end
if isempty(pool)
    cl = parcluster('Processes');
    parpool(cl, min(maxWorkers, cl.NumWorkers));
end
parfor it = 1:Niter   %#ok<*PFBNS>
    setIterationStream(masterSeed, it);           % ENERGY: one seeded stream per realisation
    uePositions = [rand(maxUsers,2).*Lscenario, rand(maxUsers,1)*heightUEVar + heightUEOffset];

    % ENERGY: common random inputs of this realisation (crn sampling)
    cPL  = cell(nDens,1);  cFadUL = cell(nDens,1);  cFadDL = cell(nDens,1);
    cLatUUL = cell(nDens,1);  cLatUDL = cell(nDens,1);
    cDemUL  = cell(nDens,nRUL,nRDL);  cDemDL = cell(nDens,nRUL,nRDL);
    % ENERGY: buffers of this realisation
    bDemUL  = zeros(Ntot,1,'single');  bDemDL  = zeros(Ntot,1,'single');
    bLtdUL  = zeros(Ntot,1,'single');  bLtdDL  = zeros(Ntot,1,'single');
    bSnrUL  = zeros(Ntot,1,'single');  bSnrDL  = zeros(Ntot,1,'single');
    bInrDL  = zeros(Ntot,1,'single');
    bRbUL   = zeros(B,L,'uint8');      bRbDL   = zeros(B,L,'uint8');
    bEbase  = zeros(L,1);  bEtda   = zeros(L,1);  bEload  = zeros(L,1);
    bUseDL  = zeros(L,1);  bUseUL  = zeros(L,1);  bOffDL  = zeros(L,1);  bOffUL  = zeros(L,1);
    bOutDL  = zeros(L,1);  bOutUL  = zeros(L,1);
    bThrSDL = zeros(L,1);  bThrSUL = zeros(L,1);
    bLatSDL = zeros(L,1);  bLatSUL = zeros(L,1);  bLtdSDL = zeros(L,1);  bLtdSUL = zeros(L,1);
    bNSrvDL = zeros(L,1);  bNSrvUL = zeros(L,1);

    bThrUL  = zeros(Ntot,1,'single');  bThrDL  = zeros(Ntot,1,'single');
    bLatUL  = zeros(Ntot,1,'single');  bLatDL  = zeros(Ntot,1,'single');
    bBlerUL = zeros(Ntot,1,'single');  bBlerDL = zeros(Ntot,1,'single');
    % Disabled results due to limited memory
    % bSinrUL = zeros(Ntot,1,'single');  bSinrDL = zeros(Ntot,1,'single');
    % bRbUL   = zeros(Ntot,1,'single');  bRbDL   = zeros(Ntot,1,'single');
    % bOutUL  = false(Ntot,1);           bOutDL  = false(Ntot,1);

    for l = 1:L
        scheduling = schedSet{List(l,1)};
        numUsers   = NuserList(List(l,2));
        SNRthBL    = SNRth(List(l,3),:);
        ptxUE      = PtxUL_list(List(l,4));   % UL power (paired)
        ptxBS      = PtxDL_list(List(l,4));   % DL power (paired)
        rateUL     = RateUL_list(List(l,5));  % UL target mean requested rate [Mb/s]
        rateDL     = RateDL_list(List(l,6));  % DL target mean requested rate [Mb/s]
        uePos      = uePositions(1:numUsers,:);
        dIdx = List(l,2);                          % ENERGY: density index of this point
        haveChannel = crn && ~isempty(cPL{dIdx});

        if haveChannel                             % ENERGY: reuse the common channel
            PL = cPL{dIdx};
        else
            %% --- Path loss UE-BS (reciprocal: shared by UL and DL) ---
            PL  = zeros(numUsers,B);
            dBP = (4*(heightBS-heightEff)*(uePos(:,3)-heightEff)*fc*1e9) / physconst('lightspeed');
            for u = 1:numUsers
                d3 = sqrt(sum((uePos(u,:)   - bsPositions(:,:)).^2,   2))';
                d2 = sqrt(sum((uePos(u,1:2) - bsPositions(:,1:2)).^2, 2))';
                w3 = zeros(1,8); w2 = zeros(1,8);
                for b = 1:B
                    if d3(b) <= Lscenario*sqrt(2)/2          % toroidal wrap-around
                        d = d3(b); d2D = d2(b);
                    else
                        for i = 1:8
                            w3(i) = sqrt(sum(((uePos(u,:)   + Proj(i,:))   - bsPositions(b,:)).^2,   2));
                            w2(i) = sqrt(sum(((uePos(u,1:2) + Proj(i,1:2)) - bsPositions(b,1:2)).^2, 2));
                        end
                        d = min([d3(b) w3]); d2D = min([d2(b) w2]);
                    end
                    if strcmp(pathLoss,'los')
                        if d2D <= dBP(u)                          % UMa LOS-like before breakpoint
                            PL(u,b) = 28 + 22*log10(d) + 20*log10(fc) + random(ShadFad,1);
                        else                                      % NLOS-like after
                            PL(u,b) = 28 + 40*log10(d) + 20*log10(fc) ...
                                      - 9*log10(dBP(u)^2 + (heightBS-uePos(u,3))^2) + random(ShadFad,1);
                        end
                    else
                        if d2D <= dBP(u)
                            plLOS = 28 + 22*log10(d) + 20*log10(fc);
                        else
                            plLOS = 28 + 40*log10(d) + 20*log10(fc) - 9*log10(dBP(u)^2 + (heightBS-uePos(u,3))^2);
                        end
                        pLOS = min(1, 18/d2D + exp(-d2D/63)*(1 - 18/d2D));
                        if rand < pLOS
                            PL(u,b) = plLOS + random(ShadFad,1);
                        else
                            PL(u,b) = max(plLOS, 13.54 + 39.08*log10(d) + 20*log10(fc) - 0.6*(uePos(u,3) - 1.5)) ...
                                      + random(ShadFadNLOS,1);
                        end
                    end
                end
            end
            if crn                                 % ENERGY: draw and keep the common inputs
                cPL{dIdx}     = PL;
                cFadUL{dIdx}  = 10*log10(-log(rand(numUsers,1)));   % Rayleigh |h|^2 ~ Exp(1)
                cFadDL{dIdx}  = 10*log10(-log(rand(numUsers,1)));
                cLatUUL{dIdx} = rand(numUsers,1);                   % frame-alignment draws U(0,1)
                cLatUDL{dIdx} = rand(numUsers,1);
            end
        end

        %% --- Received power, association and inter-cell interference ---
        PrxUL = 10.^((ptxUE - PL)/10);     % [mW] UE -> every BS
        PrxDL = 10.^((ptxBS - PL)/10);     % [mW] every BS -> UE
        [~, servBS] = min(PL, [], 2);      % best-channel association (same UL/DL)

        IulBS = zeros(B,1);                % UL interference per BS (from neighbour UEs)
        for b = 1:B
            for c = 1:B
                if c == b; continue; end
                uc = (servBS == c);
                if any(uc); IulBS(b) = IulBS(b) + mean(PrxUL(uc,b)); end
            end
        end
        sumDL = sum(PrxDL,2);              % DL interference per UE (from neighbour BSs)
        IdlUE = sumDL - PrxDL(sub2ind(size(PrxDL),(1:numUsers)',servBS));

        %% --- Per-UE SINR [dB] at the serving BS, each direction ---
        idxServ = sub2ind(size(PrxUL),(1:numUsers)',servBS);
        SINRul  = 10*log10( PrxUL(idxServ) ./ (NlinUL + IulBS(servBS)) );
        SINRdl  = 10*log10( PrxDL(idxServ) ./ (NlinDL + IdlUE) );

        %% --- Fast fading: ONE realisation per drop, same principle as the
        %     Poisson demand draw. SINRul/SINRdl come from path loss and
        %     shadowing only, so they already ARE the per-UE mean channel;
        %     the fading draw turns them into an instantaneous realisation.
        if fastFading
            if crn                                 % ENERGY: common fading draw
                SINRul_i = SINRul + cFadUL{dIdx};
                SINRdl_i = SINRdl + cFadDL{dIdx};
            else
                SINRul_i = SINRul + 10*log10(-log(rand(numUsers,1)));   %#ok<UNRCH> % |h|^2 ~ Exp(1), Rayleigh
                SINRdl_i = SINRdl + 10*log10(-log(rand(numUsers,1)));
            end
        else
            SINRul_i = SINRul;  SINRdl_i = SINRdl;             %#ok<UNRCH>
        end

        %% --- Link adaptation (MCS + actual BLER) on the INSTANTANEOUS channel ---
        [cqiUL,seUL,blUL] = linkAdapt(SINRul_i, SNRthBL, MCSse, BLERcurves);
        [cqiDL,seDL,blDL] = linkAdapt(SINRdl_i, SNRthBL, MCSse, BLERcurves);

        %% --- Rbar: MEAN rate over the fading, PF denominator only ---
        if strcmp(scheduling,'PF')
            if fastFading
                rbarUL = meanRate(SINRul, SNRthBL, MCSse);
                rbarDL = meanRate(SINRdl, SNRthBL, MCSse);
            else
                % No fading: the instantaneous channel is the mean channel,
                % so Rbar = r and PF reduces to RR.
                rbarUL = max(seUL.*(1-blUL), eps);              %#ok<UNRCH>
                rbarDL = max(seDL.*(1-blDL), eps);
            end
        else
            rbarUL = ones(numUsers,1);  rbarDL = ones(numUsers,1);  % unused
        end

        %% --- Traffic demand per direction (mean = requested rate; lambda = rate/PktSize) ---
        if crn                                     % ENERGY: common demand per (density, rates)
            if isempty(cDemUL{dIdx,List(l,5),List(l,6)})
                cDemUL{dIdx,List(l,5),List(l,6)} = random('Poisson', rateUL/PktSizeAvg, numUsers, 1).*PktSizeAvg;
                cDemDL{dIdx,List(l,5),List(l,6)} = random('Poisson', rateDL/PktSizeAvg, numUsers, 1).*PktSizeAvg;
            end
            demandUL = cDemUL{dIdx,List(l,5),List(l,6)};
            demandDL = cDemDL{dIdx,List(l,5),List(l,6)};
            latUUL   = cLatUUL{dIdx};  latUDL = cLatUDL{dIdx};
        else
            demandUL = random('Poisson', rateUL/PktSizeAvg, numUsers, 1).*PktSizeAvg; %#ok<UNRCH>
            demandDL = random('Poisson', rateDL/PktSizeAvg, numUsers, 1).*PktSizeAvg;
            latUUL   = [];  latUDL = [];               % drawn inside the scheduler, as originally
        end

        %% --- Per-BS scheduling and throughput/latency, each direction ---
        [tUL,lUL,aUL,qUL,uUL] = scheduleDirection(scheduling,servBS,cqiUL,seUL,blUL,rbarUL,demandUL,K_UL,Ttti,timeFracUL,B,numUsers,latUUL);
        [tDL,lDL,aDL,qDL,uDL] = scheduleDirection(scheduling,servBS,cqiDL,seDL,blDL,rbarDL,demandDL,K_DL,Ttti,timeFracDL,B,numUsers,latUDL);

        %% --- ENERGY: load per cell, power and energy ---
        rbULc = accumarray(servBS, aUL, [B 1]);    % RBs per BS, UL
        rbDLc = accumarray(servBS, aDL, [B 1]);    % RBs per BS, DL
        assert(all(rbULc <= K_UL) && all(rbDLc <= K_DL), 'RBs per cell exceed the budget.');
        rhoUL = rbULc/K_UL;  rhoDL = rbDLc/K_DL;   % load per cell in [0,1]
        [P_base,P_baseLoad] = bsPower(rhoDL, rhoUL, ptxBS, 'base', energy, duplex, timeFracDL, timeFracUL);
        P_tda               = bsPower(rhoDL, rhoUL, ptxBS, 'tda',  energy, duplex, timeFracDL, timeFracUL);
        tdaSavingCheck(P_base - P_tda, rhoDL, rhoUL, energy, duplex, timeFracDL, timeFracUL);
        latTdaUL = latencyTDA(servBS,cqiUL,aUL,qUL,uUL,rhoUL,lUL,Ttti,timeFracUL,B);
        latTdaDL = latencyTDA(servBS,cqiDL,aDL,qDL,uDL,rhoDL,lDL,Ttti,timeFracDL,B);
        bRbUL(:,l) = uint8(rbULc);  bRbDL(:,l) = uint8(rbDLc);
        bEbase(l)  = sum(P_base)*TobsMs;  bEtda(l) = sum(P_tda)*TobsMs;  bEload(l) = sum(P_baseLoad)*TobsMs;
        bUseUL(l)  = sum(min(demandUL,tUL))*1e6*Tobs;  bOffUL(l) = sum(demandUL)*1e6*Tobs;
        bUseDL(l)  = sum(min(demandDL,tDL))*1e6*Tobs;  bOffDL(l) = sum(demandDL)*1e6*Tobs;
        bOutUL(l)  = sum(tUL < demandUL);  bOutDL(l) = sum(tDL < demandDL);
        bThrSUL(l) = sum(tUL);       bThrSDL(l) = sum(tDL);
        % Latency is averaged over served UEs only; a UE with CQI = 0 carries
        % the 1 s marker of an unserved UE and is counted as outage instead.
        sUL = cqiUL >= 1;  sDL = cqiDL >= 1;
        bLatSUL(l) = sum(lUL(sUL));       bLatSDL(l) = sum(lDL(sDL));
        bLtdSUL(l) = sum(latTdaUL(sUL));  bLtdSDL(l) = sum(latTdaDL(sDL));
        bNSrvUL(l) = sum(sUL);            bNSrvDL(l) = sum(sDL);

        %% --- Store this operating point ---
        rows = off(l)+1 : off(l+1);
        bThrUL(rows)  = tUL;
        bThrDL(rows)  = tDL;
        bLatUL(rows)  = lUL;
        bLatDL(rows)  = lDL;
        bBlerUL(rows) = blUL;
        bBlerDL(rows) = blDL;
        bDemUL(rows)  = demandUL;  bDemDL(rows)  = demandDL;     % ENERGY
        bLtdUL(rows)  = latTdaUL;  bLtdDL(rows)  = latTdaDL;
        bSnrUL(rows)  = SINRul_i;  bSnrDL(rows)  = SINRdl_i;
        bInrDL(rows)  = 10*log10(IdlUE/NlinDL) + (energy.PrefdBm - ptxBS);   % INR scaled to the reference power
        % Disabled results due to limited memory
        % bSinrUL(rows)          = SINRul_i;
        % bSinrDL(rows)          = SINRdl_i;
        % bRbUL(rows)            = aUL;
        % bRbDL(rows)            = aDL;
        % bOutUL(rows)          = (tUL < demandUL);
        % bOutDL(rows)          = (tDL < demandDL);
    end
    % ENERGY: per-UE buffers leave the worker only for the first NiterUE
    % realisations (a cell array keeps the parfor slicing valid)
    if it <= NiterUE
        ueStore{it} = {bThrUL, bThrDL, bLatUL, bLatDL, bBlerUL, bBlerDL, ...
                       bDemUL, bDemDL, bLtdUL, bLtdDL, bSnrUL, bSnrDL, bInrDL};
    end
    results_rbUL(:,:,it) = bRbUL;   results_rbDL(:,:,it) = bRbDL;
    E_base(:,it)        = bEbase;   E_tda(:,it)         = bEtda;   E_baseLoad(:,it) = bEload;
    bitsUsefulDL(:,it)  = bUseDL;   bitsUsefulUL(:,it)  = bUseUL;
    bitsOfferedDL(:,it) = bOffDL;   bitsOfferedUL(:,it) = bOffUL;
    nOutDL(:,it)        = bOutDL;   nOutUL(:,it)        = bOutUL;
    sumThrDL(:,it)      = bThrSDL;  sumThrUL(:,it)      = bThrSUL;
    sumLatDL(:,it)      = bLatSDL;  sumLatUL(:,it)      = bLatSUL;
    sumLatTdaDL(:,it)   = bLtdSDL;  sumLatTdaUL(:,it)   = bLtdSUL;
    nSrvDL(:,it)        = bNSrvDL;  nSrvUL(:,it)        = bNSrvUL;
    % Disabled results due to limited memory
    % results_sinrUL(:,it)   = bSinrUL;
    % results_sinrDL(:,it)   = bSinrDL;
    % results_rbUL(:,it)     = bRbUL;
    % results_rbDL(:,it)     = bRbDL;
    % results_outageUL(:,it) = bOutUL;
    % results_outageDL(:,it) = bOutDL;
    if mod(it,round(Niter/10))==0
        disp(strcat('...',num2str(it),'/',num2str(Niter)));
    end
end
% ENERGY: per-UE results of the first NiterUE realisations
for it = 1:NiterUE
    [results_thrUL(:,it), results_thrDL(:,it), results_latUL(:,it), results_latDL(:,it), ...
     results_blerUL(:,it), results_blerDL(:,it), results_demUL(:,it), results_demDL(:,it), ...
     results_latTdaUL(:,it), results_latTdaDL(:,it), results_sinrUL(:,it), results_sinrDL(:,it), ...
     results_inrDL(:,it)] = ueStore{it}{:};
    ueStore{it} = [];
end
clear ueStore

%% =====================================================================
%  ENERGY: checks after the run
%  =====================================================================
% The kept per-UE results must add up to the per-point sums.
for l = 1:L
    rows = off(l)+1:off(l+1);
    d = abs(sum(double(results_thrDL(rows,:)),1) - sumThrDL(l,1:NiterUE));
    assert(all(d <= 1e-3*max(1,max(sumThrDL(l,:)))), 'Per-UE results and per-point sums disagree.');
    if ~isequal(sum(results_blerDL(rows,:) < 1,1), nSrvDL(l,1:NiterUE))
        warning('Served UEs differ between per-UE results and counts at point %d.', l);
    end
end
if crn
    % Scheduler invariance: on the same inputs every scheduler gives the same RBs per cell.
    [~,~,g] = unique(List(:,2:6),'rows');
    for k = 1:max(g)
        r = find(g==k);
        for j = 2:numel(r)
            assert(isequal(results_rbDL(:,r(j),:),results_rbDL(:,r(1),:)) && ...
                   isequal(results_rbUL(:,r(j),:),results_rbUL(:,r(1),:)), 'Load per cell differs between schedulers.');
        end
    end
    % With the UE power fixed, the UL does not depend on the BS power.
    [~,~,g] = unique([List(:,[1 2 3 5 6]) PtxUL_list(List(:,4)).'],'rows');
    for k = 1:max(g)
        r = find(g==k);
        for j = 2:numel(r)
            assert(isequal(results_rbUL(:,r(j),:),results_rbUL(:,r(1),:)) && isequal(sumThrUL(r(j),:),sumThrUL(r(1),:)), ...
                   'UL results depend on the BS power.');
        end
    end
    disp('Checks passed: scheduler invariance, UL independent of the BS power.');
end

%% =====================================================================
%  ENERGY: metrics per operating point
%  =====================================================================
bootStream = RandStream('mrg32k3a','Seed',masterSeed+1);      % own stream for the bootstrap
bootIdx    = randi(bootStream, Niter, Niter, nBoot);          % resampled realisations
EnergyTable = energyMetrics(List, schedSet, NuserDensity, NuserList, BLERlist, PtxUL_list, PtxDL_list, ...
    RateUL_list, RateDL_list, off, K_DL, K_UL, results_rbDL, results_rbUL, E_base, E_tda, E_baseLoad, ...
    bitsUsefulDL, bitsUsefulUL, bitsOfferedDL, bitsOfferedUL, nOutDL, nOutUL, bootIdx, ...
    results_thrDL, results_thrUL, results_latDL, results_latUL, results_latTdaDL, results_latTdaUL, ...
    results_blerDL, results_blerUL, sumThrDL, sumThrUL, sumLatDL, sumLatUL, sumLatTdaDL, sumLatTdaUL, nSrvDL, nSrvUL, Tobs);
assert(all(E_baseLoad(:) >= -1e-9 & E_baseLoad(:) <= E_base(:) + 1e-9), 'Load-dependent energy outside [0, total].');
% TDA should not lower the mean latency; slot rounding can do it at single points, so it is only reported.
nLow = sum(EnergyTable.LatMeanDL_TDA < EnergyTable.LatMeanDL_base) + sum(EnergyTable.LatMeanUL_TDA < EnergyTable.LatMeanUL_base);
fprintf('TDA: %d of %d (point, direction) pairs with a lower mean latency than the baseline.\n', nLow, 2*L);

%% =====================================================================
%  ENERGY: power-domain adaptation and parameter sensitivity
%  =====================================================================
% Both use the extended power sweep and work on stored results only.
PdaTable = [];  SensTable = [];
if strcmp(powerSweep,'extended')
    PdaTable = pdaSelection(List, PtxUL_list, PtxDL_list, schedSet, NuserDensity, BLERlist, RateUL_list, ...
        RateDL_list, NuserList, Tobs, E_base, E_tda, E_baseLoad, bitsUsefulDL, nOutDL, pda.delta, pda.epsilon, ...
        bootIdx, energy.PrefdBm);
    nEdge = sum(PdaTable.PstarDBm == min(PtxDL_list));
    fprintf('PDA: P* at the lowest power of the sweep for %d of %d points.\n', nEdge, numel(PdaTable.PstarDBm));
    SensTable = energySensitivity(List, PtxUL_list, PtxDL_list, results_rbDL, results_rbUL, K_DL, K_UL, energy, ...
        duplex, timeFracDL, timeFracUL, TobsMs, Ttti, schedSet, NuserDensity, BLERlist, RateUL_list, RateDL_list, ...
        NuserList, Tobs, bitsUsefulDL, nOutDL, pda);
end

clear curve BLERcurves

%% =====================================================================
%  Save the whole workspace and the result tables to figure/.
%  =====================================================================
stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
duplexTag = duplex;                                               % ENERGY: run name
if strcmp(duplex,'TDD')
    duplexTag = sprintf('TDD%d', round(100*tddFracDL));
end
if ~fastFading
    duplexTag = [duplexTag '_nofade'];
end
if strcmp(pathLoss,'los')
    duplexTag = [duplexTag '_los'];
end
runTag = ['SANDRAN_ENERGY_' samplingMode '_' powerSweep '_' duplexTag '_' stamp];
save(fullfile(outputDir,[runTag '.mat']),'-v7.3');
writetable(EnergyTable, fullfile(outputDir,[runTag '_metrics.csv']));
if ~isempty(PdaTable);  writetable(PdaTable,  fullfile(outputDir,[runTag '_pda.csv'])); end
if ~isempty(SensTable); writetable(SensTable, fullfile(outputDir,[runTag '_sensitivity.csv'])); end
disp(['Done. Saved as ' runTag]);

%% =====================================================================
%  LOCAL FUNCTIONS
%  =====================================================================
function [cqi, se, bler] = linkAdapt(sinrDB, SNRthRow, MCSse, BLERcurves)
% Link adaptation: pick the highest MCS whose SINR threshold is cleared,
% then read the operating BLER off that MCS curve. CQI=0 means outage.
    n = numel(sinrDB);
    cqi = zeros(n,1); se = zeros(n,1); bler = zeros(n,1);
    for u = 1:n
        idx    = find(sinrDB(u) >= SNRthRow, 1, 'last');
        cqi(u) = idx-1;
        se(u)  = MCSse(idx);
        if cqi(u) == 0
            bler(u) = 1;                              % below lowest MCS -> outage
        else
            curve = BLERcurves{cqi(u)};
            r = find(curve(:,1) >= sinrDB(u), 1);
            if isempty(r); bler(u) = min(curve(:,2)); else; bler(u) = curve(r,2); end
        end
    end
end
function [throughput, latency, allocPerUE, reqPerUE, latUPerUE] = scheduleDirection(scheduling, servBS, cqi, se, bler, rbar, demand, K, Ttti, timeFrac, B, numUsers, latU)
% Traffic-aware RB scheduler at every BS for one direction (UL or DL).
% Same allocation logic as the original latency-aware core: a weighted RB
% share (RR or BestCQI), then leftover RBs handed to still-unsatisfied UEs.
% Throughput is scaled by the direction's time fraction (TDD), latency
% stretched by 1/timeFrac. UEs with CQI=0 stay in outage (0 thr, 1 s lat).
% ENERGY: latU (n x 1, U(0,1)) gives the frame-alignment draws with crn
% sampling; empty -> drawn here as in the original code. Extra outputs: RB
% request per UE and the U(0,1) draw used (both needed for the TDA latency).
    throughput = zeros(numUsers,1);
    latency    = ones(numUsers,1);                   % CQI=0 (outage) -> 1 s
    allocPerUE = zeros(numUsers,1);                  % RBs granted, per UE
    reqPerUE   = zeros(numUsers,1);                  % ENERGY: RB request, per UE
    latUPerUE  = zeros(numUsers,1);                  % ENERGY: frame-alignment draw, per UE
    for b = 1:B
        atBS = find(servBS == b);
        sched = atBS(cqi(atBS) >= 1);                % schedulable users (CQI >= 1)
        if isempty(sched); continue; end

        if isempty(latU)                             % original draw (independent sampling)
            latencyOffset = rand(numel(sched),1).*Ttti + 2*Ttti;
        else                                         % ENERGY: common draw (crn sampling)
            latencyOffset = latU(sched).*Ttti + 2*Ttti;
        end
        r       = se(sched).*(1-bler(sched));        % [Mbps/RB] effective rate per RB
        reqRB   = ceil(demand(sched)./(r*timeFrac)); % RBs per active slot that deliver the demand
        allocRB = zeros(numel(sched),1);

        weight = schedWeights(scheduling, cqi(sched), r, rbar(sched));
        if round(sum(weight),3)~=1; error('The weights sum is not 1'); end

        if strcmp(scheduling,'MaxT')                 % greedy: fill the best user, then the next
            [~,ord] = sort(r,'descend');             % (weight is left defined for the residual loop)
            budget  = K;
            for i = ord'
                allocRB(i) = min(reqRB(i), budget);
                budget     = budget - allocRB(i);
            end
        else
            share = floor(weight.*K);                % first pass: weighted share, capped at request
            for rr = 1:numel(sched)
                allocRB(rr) = min(share(rr), reqRB(rr));
            end
        end

        residualRB = K - sum(allocRB);               % redistribute leftover RBs
        deltaRB    = reqRB - allocRB;
        while residualRB>0 && any(reqRB~=allocRB)
            idx = find(reqRB~=allocRB);
            [~,idxSort] = sort(weight(idx),'descend');
            weightAux = schedWeights(scheduling, cqi(sched(idx)), r(idx), rbar(sched(idx)));
            if sum(deltaRB) <= residualRB
                allocRB(idx) = reqRB(idx);
            elseif sum(floor(weightAux.*residualRB))==0
                k = 1;                               % weights too small: one RB at a time
                while residualRB>0
                    if allocRB(idx(idxSort(k))) < reqRB(idx(idxSort(k)))
                        allocRB(idx(idxSort(k))) = allocRB(idx(idxSort(k)))+1;
                        residualRB = residualRB-1;
                    end
                    k = k+1; if k>numel(idxSort); k = 1; end
                end
            else
                grant = floor(weightAux.*residualRB);
                for rr = 1:numel(idx)
                    allocRB(idx(rr)) = min(allocRB(idx(rr))+grant(rr), reqRB(idx(rr)));
                end
            end
            residualRB = K - sum(allocRB);
            deltaRB    = reqRB - allocRB;
            if sum(allocRB)>K; error('Assigned more RB than available.'); end
        end

        % Throughput scaled by time fraction; latency stretched by 1/timeFrac.
        allocPerUE(sched) = allocRB;
        throughput(sched) = allocRB.*r.*timeFrac;
        latency(sched)    = latencyOffset + (Ttti/timeFrac).*ceil(reqRB./allocRB);
        reqPerUE(sched)   = reqRB;                   % ENERGY
        latUPerUE(sched)  = (latencyOffset - 2*Ttti)/Ttti;
        starved = find(throughput(sched)==0);
        if ~isempty(starved)                         % no useful throughput: min RB from next TTI
            latency(sched(starved)) = (ceil(reqRB(starved)/min(allocRB(allocRB>0)))+1)*(Ttti/timeFrac);
        end
    end
end

function w = schedWeights(scheduling, cqi, r, rbar)
% Scheduling weights, normalised to sum 1. cqi/r/rbar are already restricted
% to the users being weighted -- either all schedulable users (first pass) or
% the still-unsatisfied subset (residual redistribution).
%   r    = se.*(1-bler)          instantaneous effective rate [Mbps/RB]
%   rbar = E_h[se.*(1-bler)]     mean rate over the fading    [Mbps/RB]
    switch scheduling
        case 'RR';      w = ones(numel(r),1);   % equal share
        case 'BestCQI'; w = cqi;                % MCS index
        case 'MaxT';    w = r;                  % effective rate
        case 'PF';      w = r./rbar;            % instantaneous / mean rate
        otherwise;      error('unknown scheduler ''%s''.', scheduling);
    end
    w = w./sum(w);
end

function rbar = meanRate(sinrMeanDB, SNRthRow, MCSse)
% E_h[ rate ] : mean rate over the fast fading [Mbps/RB], PF denominator.
%
% Computed in closed form rather than by Monte Carlo. Under Rayleigh fading
% SINR = SINRmean*|h|^2 with |h|^2 ~ Exp(1), so
%       P(SINR >= th) = exp( -10^((th_dB - sinrMean_dB)/10) )
% and the probability of landing in MCS bin k is the difference between the
% survival functions at its two thresholds. Summing MCSse over the bins gives
% the mean rate exactly, with no estimator noise.
% The (1-BLER) factor is left out: at the BLER target it is nearly the same
% for every MCS, and the weights are normalised afterwards.
    th   = SNRthRow(:).';                                   % 1 x nMCS, th(1) = -inf
    g    = 10.^((th - sinrMeanDB(:))/10);                   % n x nMCS, -inf -> 0
    P    = exp(-g) - [exp(-g(:,2:end)), zeros(numel(sinrMeanDB),1)];
    rbar = max(P * MCSse(:), eps);                          % eps guards 0/0
end

function locationMatrix = HexGrid_V2(origin, ISD, L, BSheight)
% Hexagonal BS layout wrapped onto the L x L scenario (torus).
% Returns [x y z] BS positions: a hex grid of inter-site distance ISD,
% folded into [0,L]x[0,L] so cells wrap around the scenario edges; z is
% the constant BS height BSheight. origin shifts the grid in the plane.
    localOrigin = [0 0];
    xMax = localOrigin(1)+L/2-1;
    xMin = localOrigin(1)-L/2;
    yMax = localOrigin(2)+L/2-1;
    yMin = localOrigin(2)-L/2;

    verticalDistance = ISD;                      % row spacing
    horizontalDistance = sqrt(3)*verticalDistance;

    %% horizontal coordinates
    % 1/2 number - 1 of hexagonal structures in the row that contains (0,0)
    nHexagonsRowEvenMax = floor(xMax/horizontalDistance);
    nHexagonsRowEvenMin =  ceil(xMin/horizontalDistance);
    % 1/2 number of hexagonal structures in the rows that are shifted
    nHexagonsRowOddMax = floor((xMax+0.5*horizontalDistance)/horizontalDistance);
    nHexagonsRowOddMin =  ceil((xMin+0.5*horizontalDistance)/horizontalDistance);
    
    % biggest x coordinate for even rows
    xMaxEven = nHexagonsRowEvenMax*horizontalDistance;
    xMinEven = nHexagonsRowEvenMin*horizontalDistance;
    xLocationEven = xMinEven:horizontalDistance:xMaxEven;
    
    % biggest x coordinate for odd rows
    xMaxOdd = (nHexagonsRowOddMax-0.5)*horizontalDistance;
    xMinOdd = (nHexagonsRowOddMin-0.5)*horizontalDistance;
    xLocationOdd = xMinOdd:horizontalDistance:xMaxOdd;
    
    %% vertical coordinates
    % 1/2 number - 1 of hexagonal structures in the column that contains (0,0)
    nHexagonsColumnEvenMax = floor(yMax/verticalDistance);
    nHexagonsColumnEvenMin =  ceil(yMin/verticalDistance);
    % half the number of hex structures in the half-shifted columns
    nHexagonsColumnOddMax = floor((yMax+0.5*verticalDistance)/verticalDistance);
    nHexagonsColumnOddMin =  ceil((yMin+0.5*verticalDistance)/verticalDistance);
    
    % biggest y coordinate for even rows
    yMaxEven = nHexagonsColumnEvenMax*verticalDistance;
    yMinEven = nHexagonsColumnEvenMin*verticalDistance;
    yLocationEven = yMinEven:verticalDistance:yMaxEven;
    
    % biggest y coordinate for odd rows
    yMaxOdd = (nHexagonsColumnOddMax-0.5)*verticalDistance;
    yMinOdd = (nHexagonsColumnOddMin-0.5)*verticalDistance;
    yLocationOdd = yMinOdd:verticalDistance:yMaxOdd;
    
    % create grid
    [X1, Y1] = meshgrid(xLocationEven,yLocationEven);
    [X2, Y2] = meshgrid(xLocationOdd,yLocationOdd);
    locationMatrix = [[X1(:); X2(:)] [Y1(:);Y2(:)] BSheight*ones(size([X1(:); X2(:)]))];
    locationMatrix(:,1:2) = locationMatrix(:,1:2)+origin;
    for i = 1:size(locationMatrix,1)
        if locationMatrix(i,1)>L/2
            locationMatrix(i,1) = locationMatrix(i,1)-L;
        end
        if locationMatrix(i,2)>L/2
            locationMatrix(i,2) = locationMatrix(i,2)-L;
        end
    end
    locationMatrix(:,1:2) = locationMatrix(:,1:2) + ones(size(locationMatrix,1),2).*(L/2);
end

%% =====================================================================
%  ENERGY: LOCAL FUNCTIONS
%  =====================================================================
function setIterationStream(masterSeed, it)
% One random stream per realisation (substream 'it' of a seeded mrg32k3a
% stream), so the results do not depend on the number of parfor workers.
    s = RandStream('mrg32k3a','Seed',masterSeed);
    s.Substream = it;
    RandStream.setGlobalStream(s);
end

function [P, Pload] = bsPower(rhoDL, rhoUL, ptxBSdBm, mode, E, duplex, phiDL, phiUL)
% Power per cell [relative units] from its DL and UL load (3GPP TR 38.864).
%   mode 'base': every slot active, the load is spread over the band
%   mode 'tda' : the load is packed into full-band slots and the cell is in
%                micro sleep in the other slots; the SSB slots stay active
% FDD runs DL and UL at the same time; in TDD phiDL/phiUL are the slot shares.
% Pload (base mode) is the part of the power that grows with the DL load.
    assert(all(rhoDL(:)>=0 & rhoDL(:)<=1) && all(rhoUL(:)>=0 & rhoUL(:)<=1), 'Load outside [0,1].');
    x = 10^((ptxBSdBm - E.PrefdBm)/10);                 % Ptx / Pref
    assert(x <= 1 + 1e-12, 'BS power above the reference power.');
    pdl  = @(s) E.Pstatic + E.sa*(E.A*(E.P4-E.Pstatic) + s./etaFun(s,E)*(1-E.A)*(E.P4-E.Pstatic));
    pulA = E.P3 + E.sa*(E.P5 - E.P3);                   % active UL slot
    switch mode
        case 'base'
            pDL = pdl(rhoDL*x);                         % frequency share x power share
            pUL = pulA*ones(size(rhoUL));
        case 'tda'
            ssbOnly = max(E.ssbSlotShare/phiDL - rhoDL, 0);   % DL slots that carry only the SSB
            pDL = E.P3 + rhoDL.*(pdl(x) - E.P3) + ssbOnly.*(pdl(E.ssbFreq) - E.P3);
            pUL = E.P3 + rhoUL.*(pulA - E.P3);
        otherwise
            error('mode must be ''base'' or ''tda''.');
    end
    switch duplex
        case 'FDD'
            switch E.combine
                case 'once'; P = pDL + pUL - E.P3;      % one static part for both directions
                case 'sum';  P = pDL + pUL;
                case 'max'                              % not defined for TDA (depends on slot alignment)
                    if strcmp(mode,'tda'); P = NaN(size(pDL)); else; P = max(pDL, pUL); end
                otherwise; error('Unknown FDD combination rule.');
            end
        case 'TDD'
            P = phiDL*pDL + phiUL*pUL;
        otherwise
            error('duplex must be ''FDD'' or ''TDD''.');
    end
    if nargout > 1
        P0    = bsPower(zeros(size(rhoDL)), rhoUL, ptxBSdBm, 'base', E, duplex, phiDL, phiUL);
        Pload = bsPower(rhoDL, rhoUL, ptxBSdBm, 'base', E, duplex, phiDL, phiUL) - P0;
    end
end

function eta = etaFun(s, E)
% Power efficiency of TR 38.864: 1, or the two-value option (0.76 below s = 0.5).
    eta = ones(size(s));
    if E.etaTwoValue; eta(s < 0.5) = 0.76; end
end

function tdaSavingCheck(dP, rhoDL, rhoUL, E, duplex, phiDL, phiUL)
% Compares the simulated TDA saving per cell with its closed form. Only for
% the nominal model (static part P3, eta = 1, all antennas, FDD 'once').
    if E.Pstatic ~= E.P3 || E.etaTwoValue || E.sa ~= 1; return; end
    if strcmp(duplex,'FDD') && ~strcmp(E.combine,'once'); return; end
    ssbOnly  = max(E.ssbSlotShare/phiDL - rhoDL, 0);
    ssbCost  = E.A*(E.P4-E.P3) + E.ssbFreq*(1-E.A)*(E.P4-E.P3);   % SSB-only slot above micro sleep
    expected = phiDL*(E.A*(E.P4-E.P3)*(1-rhoDL) - ssbOnly*ssbCost) + phiUL*(E.P5-E.P3)*(1-rhoUL);
    assert(max(abs(dP - expected)) < 1e-9, 'TDA saving differs from its closed form.');
end

function latTda = latencyTDA(servBS, cqi, alloc, req, U, rho, latBase, Ttti, timeFrac, B)
% Latency with TDA: a cell with load rho is active every Ttti/(timeFrac*rho) and each
% active slot carries alloc/rho RBs. At rho = 1 this is the baseline latency.
% UEs that cannot be scheduled keep their baseline value.
    latTda = latBase;
    for b = 1:B
        sched = find(servBS == b & cqi >= 1);
        if isempty(sched) || rho(b) == 0; continue; end
        r  = rho(b);  Tb = (Ttti/timeFrac)/r;
        a  = alloc(sched);  q = req(sched);
        if r == 1; nSl = ceil(q./a); else; nSl = ceil(r*q./a - 1e-9); end
        lat = 2*Ttti + U(sched)*Ttti/r + Tb*nSl;
        st  = find(a == 0);                             % starved UEs: same rule as the scheduler
        if ~isempty(st)
            amin = min(a(a>0));
            if r == 1; lat(st) = (ceil(q(st)/amin)+1)*Tb; else; lat(st) = (ceil(r*q(st)/amin - 1e-9)+1)*Tb; end
        end
        latTda(sched) = lat;
    end
end

function energySelfTest(E)
% Checks of the power model before the run starts.
    En = E;  En.Pstatic = En.P3;  En.etaTwoValue = false;  En.combine = 'once';  En.sa = 1;
    tol = 1e-9;
    % TR 38.864 end points (FDD): empty cell and full cell
    assert(abs(bsPower(0,0,En.PrefdBm,'base',En,'FDD',1,1) - (En.P5 + En.A*(En.P4-En.P3))) < tol, 'Empty-cell power is wrong.');
    assert(abs(bsPower(1,1,En.PrefdBm,'base',En,'FDD',1,1) - (En.P4 + En.P5 - En.P3)) < tol, 'Full-cell power is wrong.');
    % monotone in load and in BS power
    r = (0:0.01:1).';
    for p = [0 20 30 40 50 55]
        assert(all(diff(bsPower(r,0*r,p,'base',En,'FDD',1,1)) >= -tol), 'Power decreases with load.');
    end
    for p = 5:5:55
        assert(bsPower(1,0,p,'base',En,'FDD',1,1) >= bsPower(1,0,p-5,'base',En,'FDD',1,1), 'Power decreases with BS power.');
    end
    % TDA saving against its closed form, FDD and TDD
    for rd = [0 0.01 0.25 0.5 1]
        for ru = [0 0.5 1]
            for p = [0 30 46 55]
                tdaSavingCheck(bsPower(rd,ru,p,'base',En,'FDD',1,1) - bsPower(rd,ru,p,'tda',En,'FDD',1,1), rd, ru, En, 'FDD', 1, 1);
                for ph = [0.5 0.7]
                    tdaSavingCheck(bsPower(rd,ru,p,'base',En,'TDD',ph,1-ph) - bsPower(rd,ru,p,'tda',En,'TDD',ph,1-ph), ...
                        rd, ru, En, 'TDD', ph, 1-ph);
                end
            end
        end
    end
    % TDA equals the baseline in a full cell; an empty cell keeps only the SSB slots
    assert(abs(bsPower(1,1,55,'tda',En,'FDD',1,1) - bsPower(1,1,55,'base',En,'FDD',1,1)) < tol, 'TDA differs from the baseline at full load.');
    ssbCost = En.A*(En.P4-En.P3) + En.ssbFreq*(1-En.A)*(En.P4-En.P3);
    assert(abs(bsPower(0,0,55,'tda',En,'FDD',1,1) - (En.P3 + En.ssbSlotShare*ssbCost)) < tol, 'Empty-cell TDA power is wrong.');
    % inputs outside the model are rejected
    ok = false;
    try
        bsPower(0.5,0,56,'base',En,'FDD',1,1);
    catch
        ok = true;
    end
    assert(ok, 'BS power above the reference power was accepted.');
    ok = false;
    try
        bsPower(1.1,0,40,'base',En,'FDD',1,1);
    catch
        ok = true;
    end
    assert(ok, 'Load above 1 was accepted.');
    disp('Energy self-test passed.');
end

function T = energyMetrics(List, schedSet, NuserDensity, NuserList, BLERlist, PtxUL_list, PtxDL_list, ...
    RateUL_list, RateDL_list, off, K_DL, K_UL, rbDL, rbUL, Ebase, Etda, Eload, useDL, useUL, offDL, offUL, ...
    outDL, outUL, bootIdx, thrDL, thrUL, latDL, latUL, latTdaDL, latTdaUL, blerDL, blerUL, ...
    sThrDL, sThrUL, sLatDL, sLatUL, sLatTdaDL, sLatTdaUL, nSrvDL, nSrvUL, Tobs)
% One row per operating point. Ratios are taken over sums of all realisations
% (ESG = 1 - sum E_tda / sum E_base, EE = sum bits / sum energy). Means use
% every realisation; percentiles use the kept per-UE results. Latency is
% taken over the served UEs (CQI >= 1, i.e. BLER below 1); the unserved
% ones are reported through the outage and the served share.
    L = size(List,1);  N = size(Ebase,2);  nUE = NuserList(List(:,2)).';  den = N*nUE(:);
    T = table();
    T.Scheduler  = reshape(string(schedSet(List(:,1))),[],1);
    T.Density    = reshape(NuserDensity(List(:,2)),[],1);
    T.NumUE      = nUE(:);
    T.BLER       = reshape(BLERlist(List(:,3)),[],1);
    T.PtxUEdBm   = reshape(PtxUL_list(List(:,4)),[],1);
    T.PtxBSdBm   = reshape(PtxDL_list(List(:,4)),[],1);
    T.RateULMbps = reshape(RateUL_list(List(:,5)),[],1);
    T.RateDLMbps = reshape(RateDL_list(List(:,6)),[],1);
    T.RhoDL = zeros(L,1);  T.RhoUL = zeros(L,1);        % mean load per cell
    for l = 1:L
        T.RhoDL(l) = mean(reshape(double(rbDL(:,l,:)),[],1))/K_DL;
        T.RhoUL(l) = mean(reshape(double(rbUL(:,l,:)),[],1))/K_UL;
    end
    bits = useDL + useUL;
    T.E_base        = sum(Ebase,2);
    T.E_tda         = sum(Etda,2);
    T.LoadShareBase = sum(Eload,2)./sum(Ebase,2);
    T.EE_base       = sum(bits,2)./sum(Ebase,2);        % bit / (rel. power x ms)
    T.EE_tda        = sum(bits,2)./sum(Etda,2);
    T.ESG_TDA       = 100*(1 - sum(Etda,2)./sum(Ebase,2));
    [lo, hi] = bootRatioCI(Etda, Ebase, bootIdx, @(a,b) 100*(1-a./b));  T.ESG_TDA_lo = lo;  T.ESG_TDA_hi = hi;
    [lo, hi] = bootRatioCI(bits, Ebase, bootIdx, @(a,b) a./b);          T.EE_base_lo = lo;  T.EE_base_hi = hi;
    T.SatDL    = sum(useDL,2)./sum(offDL,2);            % share of the offered traffic delivered
    T.SatUL    = sum(useUL,2)./sum(offUL,2);
    T.OutageDL = sum(outDL,2)./den;
    T.OutageUL = sum(outUL,2)./den;
    T.UsefulDLMbpsPerUE = sum(useDL,2)./den/1e6/Tobs;   % bits per snapshot -> Mb/s
    T.UsefulULMbpsPerUE = sum(useUL,2)./den/1e6/Tobs;
    T.ThrMeanDL = sum(sThrDL,2)./den;       T.ThrMeanUL = sum(sThrUL,2)./den;
    T.ServedDL = sum(nSrvDL,2)./den;        T.ServedUL = sum(nSrvUL,2)./den;
    T.LatMeanDL_base = sum(sLatDL,2)./sum(nSrvDL,2);  T.LatMeanDL_TDA = sum(sLatTdaDL,2)./sum(nSrvDL,2);
    T.LatMeanUL_base = sum(sLatUL,2)./sum(nSrvUL,2);  T.LatMeanUL_TDA = sum(sLatTdaUL,2)./sum(nSrvUL,2);
    c = NaN(L,1);
    T.ThrP5DL = c;  T.ThrP5UL = c;
    T.LatP95DL_base = c;  T.LatP95DL_TDA = c;  T.LatP95UL_base = c;  T.LatP95UL_TDA = c;
    for l = 1:L
        rows = off(l)+1:off(l+1);
        a = double(thrDL(rows,:));     T.ThrP5DL(l) = prctile(a(:),5);
        a = double(thrUL(rows,:));     T.ThrP5UL(l) = prctile(a(:),5);
        v = blerDL(rows,:) < 1;  w = blerUL(rows,:) < 1;     % served UEs
        if any(v(:))
            a = double(latDL(rows,:));     T.LatP95DL_base(l) = prctile(a(v),95);
            a = double(latTdaDL(rows,:));  T.LatP95DL_TDA(l)  = prctile(a(v),95);
        end
        if any(w(:))
            a = double(latUL(rows,:));     T.LatP95UL_base(l) = prctile(a(w),95);
            a = double(latTdaUL(rows,:));  T.LatP95UL_TDA(l)  = prctile(a(w),95);
        end
    end
end

function [lo, hi] = bootRatioCI(num, den, bootIdx, f)
% 95% bootstrap interval of f(sum num, sum den); whole realisations are
% resampled, with the same indices for numerator and denominator.
    nB = size(bootIdx,2);  v = zeros(size(num,1),nB);
    for k = 1:nB
        id = bootIdx(:,k);
        v(:,k) = f(sum(num(:,id),2), sum(den(:,id),2));
    end
    lo = prctile(v,2.5,2);  hi = prctile(v,97.5,2);
end

function T = pdaSelection(List, PtxUL_list, PtxDL_list, schedSet, NuserDensity, BLERlist, RateUL_list, ...
    RateDL_list, NuserList, Tobs, Ebase, Etda, Eload, useDL, outDL, delta, epsilon, bootIdx, pTop)
% Power-domain adaptation. For every (scheduler, density, BLER, rates) it
% picks the lowest BS power P* (up to pTop) whose mean DL user throughput is
% within delta and whose DL outage is within epsilon of the values at pTop.
% ESG of PDA and TDA+PDA are relative to the baseline at pTop. The intervals
% repeat the whole selection, P* included, on every bootstrap resample; they
% are skipped when bootIdx is empty.
    N = size(Ebase,2);
    onSweep = PtxUL_list(List(:,4)).' == PtxUL_list(end) & PtxDL_list(List(:,4)).' <= pTop;
    [keys,~,g] = unique(List(onSweep,[1 2 3 5 6]),'rows');
    idx = find(onSweep);  nK = size(keys,1);  c = NaN(nK,1);
    T = table();
    T.Scheduler  = reshape(string(schedSet(keys(:,1))),[],1);
    T.Density    = reshape(NuserDensity(keys(:,2)),[],1);
    T.BLER       = reshape(BLERlist(keys(:,3)),[],1);
    T.RateULMbps = reshape(RateUL_list(keys(:,4)),[],1);
    T.RateDLMbps = reshape(RateDL_list(keys(:,5)),[],1);
    T.PstarDBm = c;  T.ThrDL_Pstar = c;  T.ThrDL_Pref = c;  T.OutDL_Pstar = c;  T.OutDL_Pref = c;
    T.ESG_TDA = c;  T.ESG_PDA = c;  T.ESG_TDA_PDA = c;  T.ESG_PDA_bound = c;
    T.ESG_PDA_lo = c;  T.ESG_PDA_hi = c;  T.ESG_TDA_PDA_lo = c;  T.ESG_TDA_PDA_hi = c;
    T.PstarDBm_lo = c;  T.PstarDBm_hi = c;
    for k = 1:nK
        rows = idx(g==k);
        [pw,ord] = sort(PtxDL_list(List(rows,4)));  rows = rows(ord);
        nUE = NuserList(keys(k,2));
        Q = sum(useDL(rows,:),2)/(N*nUE*Tobs*1e6);       % mean delivered DL throughput per UE [Mb/s]
        O = sum(outDL(rows,:),2)/(N*nUE);                % DL outage
        iR = numel(rows);                                % reference = highest power
        iS = find(Q >= (1-delta)*Q(iR) & O <= O(iR) + epsilon, 1, 'first');
        eRef = Ebase(rows(iR),:);  ePda = Ebase(rows(iS),:);  eBoth = Etda(rows(iS),:);
        T.PstarDBm(k) = pw(iS);  T.ThrDL_Pstar(k) = Q(iS);  T.ThrDL_Pref(k) = Q(iR);
        T.OutDL_Pstar(k) = O(iS);  T.OutDL_Pref(k) = O(iR);
        T.ESG_TDA(k)     = 100*(1 - sum(Etda(rows(iR),:))/sum(eRef));
        T.ESG_PDA(k)     = 100*(1 - sum(ePda)/sum(eRef));
        T.ESG_TDA_PDA(k) = 100*(1 - sum(eBoth)/sum(eRef));
        T.ESG_PDA_bound(k) = 100*sum(Eload(rows(iR),:))/sum(eRef);   % PDA can only remove the load-dependent part
        assert(T.ESG_PDA(k) <= T.ESG_PDA_bound(k) + 1e-9, 'PDA saving above its bound.');
        if ~isempty(bootIdx)
            nB = size(bootIdx,2);  vP = zeros(nB,1);  vB = zeros(nB,1);  vS = zeros(nB,1);
            Eb = Ebase(rows,:);  Et = Etda(rows,:);  U = useDL(rows,:);  Ou = outDL(rows,:);
            for b = 1:nB
                id = bootIdx(:,b);
                Qb = sum(U(:,id),2)/(N*nUE*Tobs*1e6);  Ob = sum(Ou(:,id),2)/(N*nUE);
                ib = find(Qb >= (1-delta)*Qb(iR) & Ob <= Ob(iR) + epsilon, 1, 'first');
                er = sum(Eb(iR,id));
                vP(b) = 100*(1 - sum(Eb(ib,id))/er);  vB(b) = 100*(1 - sum(Et(ib,id))/er);  vS(b) = pw(ib);
            end
            T.ESG_PDA_lo(k)     = prctile(vP,2.5);  T.ESG_PDA_hi(k)     = prctile(vP,97.5);
            T.ESG_TDA_PDA_lo(k) = prctile(vB,2.5);  T.ESG_TDA_PDA_hi(k) = prctile(vB,97.5);
            T.PstarDBm_lo(k)    = prctile(vS,2.5);  T.PstarDBm_hi(k)    = prctile(vS,97.5);
        end
    end
end

function S = energySensitivity(List, PtxUL_list, PtxDL_list, rbDL, rbUL, K_DL, K_UL, E, duplex, phiDL, phiUL, ...
    TobsMs, Ttti, schedSet, NuserDensity, BLERlist, RateUL_list, RateDL_list, NuserList, Tobs, useDL, outDL, pda)
% Sensitivity of the ESG to the power-model parameters, the SSB beams and the
% PDA tolerance. Energies are recomputed from the stored RBs (the radio does
% not change), then PDA is selected again. One row per (case, PDA point).
    cases = {'Nominal',          struct(),                                          pda.delta;
             'A = 0.1',          struct('A',0.1),                                   pda.delta;
             'A = 0.7',          struct('A',0.7),                                   pda.delta;
             'DL static 1.5 P3', struct('Pstatic',1.5*E.P3),                        pda.delta;
             'Two-value eta',    struct('etaTwoValue',true),                        pda.delta;
             'Category 2',       struct('P3',5.5,'P4',32,'P5',6.5,'Pstatic',5.5),   pda.delta;
             'SSB 8 beams',      struct('ssbSlotShare',4*Ttti/E.ssbPeriod),         pda.delta;
             'PDA delta 2%',     struct(),                                          0.02;
             'PDA delta 10%',    struct(),                                          0.10};
    if strcmp(duplex,'FDD')
        cases = [cases; {'FDD sum', struct('combine','sum'), pda.delta; 'FDD max', struct('combine','max'), pda.delta}];
    end
    L = size(List,1);  N = size(rbDL,3);  nB = size(rbDL,1);
    S = [];
    for c = 1:size(cases,1)
        Ec = E;  f = fieldnames(cases{c,2});
        for j = 1:numel(f); Ec.(f{j}) = cases{c,2}.(f{j}); end
        if ~any(PtxDL_list == Ec.PrefdBm)                % the reference power must be a simulated power
            fprintf('Sensitivity case "%s" skipped: %g dBm is not among the simulated BS powers.\n', cases{c,1}, Ec.PrefdBm);
            continue
        end
        Eb = NaN(L,N);  Et = NaN(L,N);  El = NaN(L,N);
        for l = 1:L
            p = PtxDL_list(List(l,4));
            if p > Ec.PrefdBm; continue; end            % outside this model
            rd = reshape(double(rbDL(:,l,:)),nB,N)/K_DL;
            ru = reshape(double(rbUL(:,l,:)),nB,N)/K_UL;
            [pb, pl] = bsPower(rd, ru, p, 'base', Ec, duplex, phiDL, phiUL);
            Eb(l,:) = sum(pb,1)*TobsMs;  El(l,:) = sum(pl,1)*TobsMs;
            Et(l,:) = sum(bsPower(rd, ru, p, 'tda', Ec, duplex, phiDL, phiUL),1)*TobsMs;
        end
        pTop = max(PtxDL_list(PtxDL_list <= Ec.PrefdBm));
        R = pdaSelection(List, PtxUL_list, PtxDL_list, schedSet, NuserDensity, BLERlist, RateUL_list, ...
            RateDL_list, NuserList, Tobs, Eb, Et, El, useDL, outDL, cases{c,3}, pda.epsilon, [], pTop);
        X = table();
        X.Case       = repmat(string(cases{c,1}), numel(R.PstarDBm), 1);
        X.Scheduler  = R.Scheduler;   X.Density    = R.Density;     X.BLER = R.BLER;
        X.RateULMbps = R.RateULMbps;  X.RateDLMbps = R.RateDLMbps;  X.PstarDBm = R.PstarDBm;
        X.ESG_TDA    = R.ESG_TDA;     X.ESG_PDA    = R.ESG_PDA;     X.ESG_TDA_PDA = R.ESG_TDA_PDA;
        S = [S; X]; %#ok<AGROW>
    end
end
