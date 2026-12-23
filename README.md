# SANDRAN: System-level ANalysis and Design of Radio Access Networks

SANDRAN is a modular MATLAB-based system-level simulator for the performance evaluation of 5G and 6G Radio Access Networks (RANs). It adopts a snapshot-based Monte Carlo methodology to rapidly evaluate throughput, latency, SINR, Block Error Rate (BLER), and outage under different deployment configurations and radio resource management strategies.

Unlike full-stack discrete-event simulators, SANDRAN focuses on the dominant radio-access mechanisms, enabling fast design-space exploration, sensitivity analysis, and rapid evaluation of new radio-access algorithms.

Starting from version 2.0, SANDRAN also evaluates the energy consumed by the base stations. QoS and energy are computed within the same simulation and from the same resource allocation, so that the energy saved by a technique and the service it costs are obtained together.

## Versions

- **v2.0** (this version): radio simulator with the base-station energy module.
- **v1.0**: radio simulator developed for the DS-RT 2026 paper. It is available in the [v1.0 release](https://github.com/igghins/SANDRAN/releases/tag/v1.0).

## What's new in v2.0

Compared with v1.0, this version adds:

- **Energy module.** The power of every base station follows from the load of its cell (the resource blocks used in UL and DL) through the power model of 3GPP TR 38.864 (Category 1, Set 1, relative power units). The module only reads the scheduler output, so it does not change the radio results.
- **Energy-saving techniques.** Time-domain adaptation (TDA), in which a cell packs its traffic into fewer slots and enters micro sleep in the others, and power-domain adaptation (PDA), which selects the lowest BS transmit power that keeps the DL throughput and outage within a tolerance. The energy saving gain and the energy efficiency are computed for the baseline, TDA, PDA and TDA+PDA.
- **Channel model.** The 3GPP TR 38.901 UMa model with LoS probability and LoS/NLoS shadowing, next to the LoS-only path loss of v1.0.
- **Fast fading.** One Rayleigh sample per UE and direction on top of path loss and shadowing (can be disabled).
- **Scheduling.** Maximum Throughput and Proportional Fair, in addition to Round Robin and Best CQI.
- **Larger parameter sweep.** BS transmit power up to 55 dBm with a fixed UE power, and more requested rates in UL and DL.
- **Monte Carlo methodology.** Common random numbers across operating points, one MRG32k3a random substream per realization, so that the results do not depend on the number of parallel workers, and percentile bootstrap confidence intervals.
- **Consistency checks.** The run stops if the implementation violates a property of the model, e.g. a cell using more RBs than available, a TDA saving different from its closed-form value, or different loads for different schedulers.
- **Sensitivity analysis.** The energy results are recomputed for alternative power-model settings from the stored loads, without repeating the radio simulation.
- **Result files.** Besides the MATLAB workspace, every run writes the main indicators of each operating point to CSV tables.

## Features

The simulator includes models for:

- Hexagonal cellular deployments with configurable inter-site distance
- Snapshot Monte Carlo evaluation over multiple independent network realizations
- Uplink and downlink simulation within the same framework
- FDD and TDD with configurable DL share
- Frequency reuse 1 with inter-cell interference
- Radio propagation and path-loss modeling (UMa or LoS-only)
- Rayleigh fast fading
- Cell association
- SINR computation
- Link adaptation based on BLER-vs-SINR curves
- Traffic generation
- Resource Block (RB) scheduling (RR, Best CQI, MaxT, PF)
- Throughput, latency, BLER, and outage evaluation
- Base-station power and energy consumption
- Time-domain and power-domain adaptation, energy saving gain and energy efficiency

The modular architecture allows individual blocks to be replaced or extended without modifying the remaining simulation chain.

## Repository structure

    SANDRAN_simulator.m   Main simulation engine (radio chain and energy module)
    BLERcurves5G.mat      BLER vs SINR curves used for link adaptation

## Requirements

- MATLAB R2023a or later
- Statistics and Machine Learning Toolbox
- Parallel Computing Toolbox
- Phased Array System Toolbox (only for the `physconst` function)

Each parallel worker needs about 1 GB of memory; the number of workers is set by `maxWorkers` in the script. With the default parameters, a run produces about 1 to 2 GB of result files.

## Running the simulator

Open MATLAB in the repository folder and run

    SANDRAN_simulator

The script automatically:

1. loads the BLER curves;
2. initializes the simulation parameters;
3. generates multiple random network realizations;
4. evaluates every parameter configuration;
5. computes SINR, throughput, latency, BLER, and outage;
6. computes the power and energy of every base station, with and without energy saving;
7. stores all generated results for offline analysis.

## Configurable parameters

The main simulation parameters are grouped at the beginning of the script.

### Fixed parameters

These remain constant throughout a study and include, among others:

- simulation area
- inter-site distance
- carrier frequency
- bandwidth
- duplexing mode (FDD/TDD)
- numerology
- number of Monte Carlo iterations
- noise figures
- packet size
- channel model and fast fading
- power-model parameters and PDA tolerances
- random seed

### Swept parameters

For every Monte Carlo realization, the simulator evaluates all combinations of:

- scheduling policy (RR, Best CQI, MaxT, PF)
- user density
- BLER target
- BS transmit power (and UE transmit power in the original power sweep)
- uplink traffic demand
- downlink traffic demand

This exhaustive parameter sweep enables efficient design-space exploration.

## Simulation workflow

Each Monte Carlo realization follows the processing chain

    Deployment
        ↓
    Propagation
        ↓
    Cell association
        ↓
    Inter-cell interference and SINR computation
        ↓
    Fast fading
        ↓
    Link adaptation
        ↓
    Traffic generation
        ↓
    Resource scheduling
        ↓
    QoS evaluation
        ↓
    BS power model
        ↓
    Energy consumption, energy saving and energy efficiency

The resulting Quality of Service (QoS) metrics include:

- SINR
- throughput
- latency
- BLER
- outage probability

for both uplink and downlink, and the energy metrics include:

- power and energy of every base station
- energy saving gain of TDA, PDA and TDA+PDA
- energy efficiency
- transmit power selected by PDA

## Citation

If you use SANDRAN in your research, please cite the associated publication.

Version 1.0 has been developed to support the paper

A. Piccioni, K. Kondepu and A. Marotta, "**SANDRAN: A Modular System-Level Simulator for Real-Time Evaluation of 6G Radio Access Networks**," 2026 30th International Symposium on Distributed Simulation and Real Time Applications (DS-RT), Padua, Italy, 2026, pp. 1-8, doi: 10.1109/DS-RT71368.2026.11726827.

This project is licensed under the MIT License - see the [MIT](https://choosealicense.com/licenses/mit/) file for details.
