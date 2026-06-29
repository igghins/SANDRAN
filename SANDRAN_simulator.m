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
%        scheduling {RR, BestCQI} x user density x BLER target x Tx-power
%  while the FIXED parameters (duplex, RB/time split, numerology, ISD,
%  Lscenario, ...) stay constant.
%
%  Uplink   (UE -> BS): UE transmits; interference from the UEs of the
%                       neighbouring cells (one average interferer/cell).
%  Downlink (BS -> UE): BS transmits; interference from the neighbouring
%                       BSs (all on, reuse-1 worst case).
%  Path loss is reciprocal, so the same channel feeds both directions.
%
%  The script ends with a save() of the whole workspace. Plots_DSRT.m
%  loads it, post-processes the per-UE results into means and CDFs, and
%  draws the figures.
% =====================================================================

clear; clc;
close all;
load('BLERcurves5G.mat');     % BLER-vs-SINR curves, one cell per MCS

%% =====================================================================
%  FIXED PARAMETERS (constant across the whole campaign)
%  =====================================================================
Niter      = 1000;              % number of Monte Carlo iterations
Lscenario  = 3e3;               % [m]  square scenario side
ISD        = 500;               % [m]  inter-site distance
areaKm2    = (Lscenario/1e3)^2; % scenario area [km^2], for user density

% --- Duplexing (fixed: chosen once for the whole campaign) ---
duplex     = 'FDD';             % 'FDD' or 'TDD'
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
%  SWEPT PARAMETERS (re-evaluated for every value, every Monte Carlo iter)
%  =====================================================================
schedSet      = {'RR','BestCQI'};               % scheduler types
NuserDensity  = 10:5:40;                        % [UE/km^2] user density
BLERlist      = [1e-1 1e-4];                    % BLER targets
PtxUL_list    = 0:10:20;                        % [dBm] UE Tx power (UL)
PtxDL_list    = 0:10:20;                        % [dBm] BS Tx power (DL), paired with PtxUL
RateUL_list   = 5:5:20;                         % [Mb/s] target mean requested rate per UE (UL)
RateDL_list   = 10:10:40;                       % [Mb/s] target mean requested rate per UE (DL)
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

%% =====================================================================
%  CORE: Monte Carlo loop. Results stored per (iteration, operating point).
%  =====================================================================
% Per-UE vectors (UL & DL), pooled later by Plots_DSRT.m.
thrUL = cell(Niter,L);  latUL = cell(Niter,L);  blerUL = cell(Niter,L);  sinrUL = cell(Niter,L);
thrDL = cell(Niter,L);  latDL = cell(Niter,L);  blerDL = cell(Niter,L);  sinrDL = cell(Niter,L);
% Per-UE outage flags: 1 if the UE throughput is below its requested rate, else 0.
OutUL = cell(Niter,L);  OutDL = cell(Niter,L);

disp(strcat('Simulating [',duplex,'], Niter=',num2str(Niter),' (',string(datetime),') ...'));
maxUsers = max(NuserList);

% Monte Carlo iterations run in parallel: each iteration is independent and
% writes its own row of the result cells (sliced by 'it'). Within an
% iteration the operating points share the same UE drop (common random
% numbers across the swept parameters).
% The swept lists and scenario constants below are read-only and shared by
% every iteration, so broadcasting them to the workers is intentional and
% unavoidable -> silence the (informational) broadcast-variable analyzer hint.
parfor it = 1:Niter   %#ok<*PFBNS>
    uePositions = [rand(maxUsers,2).*Lscenario, rand(maxUsers,1)*heightUEVar + heightUEOffset];

    for l = 1:L
        scheduling = schedSet{List(l,1)};
        numUsers   = NuserList(List(l,2));
        SNRthBL    = SNRth(List(l,3),:);
        ptxUE      = PtxUL_list(List(l,4));   % UL power (paired)
        ptxBS      = PtxDL_list(List(l,4));   % DL power (paired)
        rateUL     = RateUL_list(List(l,5));  % UL target mean requested rate [Mb/s]
        rateDL     = RateDL_list(List(l,6));  % DL target mean requested rate [Mb/s]
        uePos      = uePositions(1:numUsers,:);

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
                if d2D <= dBP(u)                          % UMa LOS-like before breakpoint
                    PL(u,b) = 28 + 22*log10(d) + 20*log10(fc) + random(ShadFad,1);
                else                                      % NLOS-like after
                    PL(u,b) = 28 + 40*log10(d) + 20*log10(fc) ...
                              - 9*log10(dBP(u)^2 + (heightBS-uePos(u,3))^2) + random(ShadFad,1);
                end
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

        %% --- Link adaptation (MCS + actual BLER) per direction ---
        [cqiUL,seUL,blUL] = linkAdapt(SINRul, SNRthBL, MCSse, BLERcurves);
        [cqiDL,seDL,blDL] = linkAdapt(SINRdl, SNRthBL, MCSse, BLERcurves);

        %% --- Traffic demand per direction (mean = requested rate; lambda = rate/PktSize) ---
        demandUL = random('Poisson', rateUL/PktSizeAvg, numUsers, 1).*PktSizeAvg;
        demandDL = random('Poisson', rateDL/PktSizeAvg, numUsers, 1).*PktSizeAvg;

        %% --- Per-BS scheduling and throughput/latency, each direction ---
        [tUL,lUL] = scheduleDirection(scheduling,servBS,cqiUL,seUL,blUL,demandUL,K_UL,Ttti,timeFracUL,B,numUsers);
        [tDL,lDL] = scheduleDirection(scheduling,servBS,cqiDL,seDL,blDL,demandDL,K_DL,Ttti,timeFracDL,B,numUsers);

        %% --- Store this operating point ---
        thrUL{it,l}=single(tUL);
        thrDL{it,l}=single(tDL);
        latUL{it,l}=single(lUL);
        latDL{it,l}=single(lDL);
        blerUL{it,l}=single(blUL);
        blerDL{it,l}=single(blDL);
        sinrUL{it,l}=single(SINRul);
        sinrDL{it,l}=single(SINRdl);
        OutUL{it,l}=(tUL < demandUL);
        OutDL{it,l}=(tDL < demandDL);
    end
    if mod(it,round(Niter/10))==0
        disp(strcat('...',num2str(it),'/',num2str(Niter)));
    end
end

%% =====================================================================
%  Save the whole workspace -- Plots_DSRT.m loads it and post-processes.
%  =====================================================================
save(strcat('Simulation_DS-RT_Niter',num2str(Niter),'.mat'));
disp(strcat('Done (',string(datetime),'). Workspace saved to Simulation_DS-RT.mat'));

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

function [throughput, latency] = scheduleDirection(scheduling, servBS, cqi, se, bler, demand, K, Ttti, timeFrac, B, numUsers)
% Traffic-aware RB scheduler at every BS for one direction (UL or DL).
% Same allocation logic as the original latency-aware core: a weighted RB
% share (RR or BestCQI), then leftover RBs handed to still-unsatisfied UEs.
% Throughput is scaled by the direction's time fraction (TDD), latency
% stretched by 1/timeFrac. UEs with CQI=0 stay in outage (0 thr, 1 s lat).
    throughput = zeros(numUsers,1);
    latency    = ones(numUsers,1);                   % CQI=0 (outage) -> 1 s
    for b = 1:B
        atBS = find(servBS == b);
        sched = atBS(cqi(atBS) >= 1);                % schedulable users (CQI >= 1)
        if isempty(sched); continue; end

        latencyOffset = rand(numel(sched),1).*Ttti + 2*Ttti;
        reqRB   = ceil(demand(sched)./se(sched));
        allocRB = zeros(numel(sched),1);
        switch scheduling
            case 'RR';      weight = ones(numel(sched),1)/numel(sched);
            case 'BestCQI'; weight = cqi(sched)./sum(cqi(sched));
            otherwise;      error('scheduling must be ''RR'' or ''BestCQI''.');
        end
        if round(sum(weight),3)~=1; error('The weights sum is not 1'); end

        share = floor(weight.*K);                    % first pass: weighted share, capped at request
        for rr = 1:numel(sched)
            allocRB(rr) = min(share(rr), reqRB(rr));
        end

        residualRB = K - sum(allocRB);               % redistribute leftover RBs
        deltaRB    = reqRB - allocRB;
        while residualRB>0 && any(reqRB~=allocRB)
            idx = find(reqRB~=allocRB);
            [~,idxSort] = sort(weight(idx),'descend');
            switch scheduling
                case 'RR';      weightAux = ones(numel(idx),1)/numel(idx);
                case 'BestCQI'; weightAux = cqi(sched(idx))./sum(cqi(sched(idx)));
            end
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
        throughput(sched) = allocRB.*se(sched).*(1-bler(sched)).*timeFrac;
        latency(sched)    = latencyOffset + (Ttti/timeFrac).*ceil(reqRB./allocRB);
        starved = find(throughput(sched)==0);
        if ~isempty(starved)                         % no useful throughput: min RB from next TTI
            latency(sched(starved)) = (ceil(reqRB(starved)/min(allocRB(allocRB>0)))+1)*(Ttti/timeFrac);
        end
    end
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
    horizontalDistance = sqrt(3)*verticalDistance; % 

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
