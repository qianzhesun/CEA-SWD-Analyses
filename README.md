# CEA-SWD-Analyses

R code and simulation studies for evaluating statistical methods for cost-effectiveness analysis in stepped wedge cluster-randomized trials (SW-CRTs).

## Overview

This repository contains the simulation code, analysis scripts, and data-example analyses associated with the study:

**Statistical analysis of cost effectiveness data from stepped wedge cluster-randomized trials: Which methods should be used?**

The study investigates statistical methods for estimating the incremental net monetary benefit (INMB) in cross-sectional stepped wedge cluster-randomized trials.

The methods considered include:

- Bivariate linear mixed models (LMMs)
- Generalized estimating equations (GEEs)
- Two-stage bootstrap (TSB) procedures
- Period-stratified two-stage bootstrap (TSB-PP)

The simulation studies evaluate the impact of correlation structure, outcome scaling, intracluster correlation, trial design, and skewed cost distributions on estimation and statistical inference.

## Repository Structure

- `Simple Exchangeable/`  
  Simulation code and results under the simple exchangeable correlation structure.

- `Nested Exchangeable/`  
  Simulation code and results under the nested exchangeable correlation structure.

- `Data Example/`  
  Code for the illustrative data analysis.

- `utils_SWCRT.R`  
  Utility functions used across simulation and analysis scripts.

## Statistical Methods

The analyses compare several approaches for estimating the INMB:

1. Linear mixed models with simple exchangeable correlation
2. Linear mixed models with nested exchangeable correlation
3. GEE with working independence
4. GEE with simple exchangeable working correlation
5. Standard two-stage bootstrap
6. Period-stratified two-stage bootstrap (TSB-PP)

Methods are evaluated using simulation metrics including:

- Bias
- Root mean squared error (RMSE)
- Empirical standard deviation
- Average estimated standard error
- Confidence interval coverage
- Interval width
- Type I error
- Convergence rate

## Period-Stratified Two-Stage Bootstrap

The proposed period-stratified two-stage bootstrap (TSB-PP) resamples individuals separately within each observed cluster-period.

This preserves the observed cluster-period composition, sample sizes, and treatment allocation within each resampled cluster.

## Software

The analyses are implemented in **R**.

Key packages used include:

- `lme4`
- `nlme`
- `geepack`
- `clubSandwich`
- `numDeriv`

Custom functions are used for the bivariate mixed-effects models, simulation procedures, and bootstrap analyses.

## Manuscript

This repository accompanies the manuscript:

**Statistical analysis of cost effectiveness data from stepped wedge cluster-randomized trials: Which methods should be used?**

## Citation

Citation information will be updated upon publication.
