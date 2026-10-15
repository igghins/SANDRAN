# SANDRAN: System-level ANalysis and Design of Radio Access Networks

SANDRAN is a modular MATLAB-based system-level simulator for the performance evaluation of 5G and 6G Radio Access Networks (RANs). It adopts a snapshot-based Monte Carlo methodology to rapidly evaluate throughput, latency, SINR, Block Error Rate (BLER), and outage under different deployment configurations and radio resource management strategies.

Unlike full-stack discrete-event simulators, SANDRAN focuses on the dominant radio-access mechanisms, enabling fast design-space exploration, sensitivity analysis, and rapid evaluation of new radio-access algorithms.

## Features

The simulator includes models for:

- Hexagonal cellular deployments with configurable inter-site distance
- Snapshot Monte Carlo evaluation over multiple independent network realizations
- Uplink and downlink simulation within the same framework
- Frequency reuse 1 with inter-cell interference
- Radio propagation and path-loss modeling
- Cell association
- SINR computation
- Link adaptation based on BLER-vs-SINR curves
- Traffic generation
- Resource Block (RB) scheduling
- Throughput, latency, BLER, and outage evaluation

The modular architecture allows individual blocks to be replaced or extended without modifying the remaining simulation chain.

## Repository structure

Simulator_DSRT.m      Main simulation engine
BLERcurves5G.mat      BLER vs SINR curves used for link adaptation

The simulator stores all simulation outputs in the MATLAB workspace, which can subsequently be used for post-processing and figure generation.

## Running the simulator

The simulator is entirely contained in the file SANDRAN_simulator.m, simply open the script in MATLAB and execute it.

The script automatically:

1. loads the BLER curves;
2. initializes the simulation parameters;
3. generates multiple random network realizations;
4. evaluates every parameter configuration;
5. computes SINR, throughput, latency, BLER, and outage;
6. stores all generated results for offline analysis.

No additional toolboxes are required beyond the standard MATLAB functions used by the simulator.

## Configurable parameters

The main simulation parameters are grouped at the beginning of the script.

### Fixed parameters

These remain constant throughout an entire simulation campaign and include, among others:

- simulation area
- inter-site distance
- carrier frequency
- bandwidth
- duplexing mode (FDD/TDD)
- numerology
- number of Monte Carlo iterations
- noise figures
- packet size

### Swept parameters

For every Monte Carlo realization, the simulator evaluates all combinations of:

- scheduling policy (Round Robin or Best CQI)
- user density
- BLER target
- uplink transmit power
- downlink transmit power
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
Inter-cell interference
    ↓
SINR computation
    ↓
Link adaptation
    ↓
Traffic generation
    ↓
Resource scheduling
    ↓
QoS evaluation

The resulting Quality of Service (QoS) metrics include:

- SINR
- throughput
- latency
- BLER
- outage probability

for both uplink and downlink.

## Citation

If you use SANDRAN in your research, please cite the associated publication.

This version of the simulator has been developed to support the paper

> **SANDRAN: A Modular System-Level Simulator for Real-Time Evaluation of 6G Radio Access Networks**

Accepted for publication to the **29th IEEE/ACM International Symposium on Distributed Simulation and Real Time Applications (DS-RT 2026)**.

This project is licensed under the MIT License - see the [MIT](https://choosealicense.com/licenses/mit/) file for details.
