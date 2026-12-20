# Catheter-Based Therapies for Intermediate-High-Risk Pulmonary Embolism

R code and analysis data accompanying the manuscript
"Catheter-Based Therapies for Intermediate-High-Risk Pulmonary Embolism:
Bayesian Network Meta-Analysis of Randomized Trials".

## Files

- `G01_pairwise_analyses.R`: Bayesian pairwise meta-analyses.
- `G02_NMA.R`: Bayesian network meta-analyses.
- `G03_prior_sensitivity.R`: Fixed-effect and prior sensitivity analyses.
- `G04_diagnostics.R`: Convergence diagnostics and trace plots.
- `output/analysis_data.rds`: Analysis-ready aggregate trial-level data.

## Reproducing the analyses

The analyses were performed using R (version 4.4.2) and brms.

Required R packages:
brms, posterior, dplyr, tidyr, stringr, purrr, ggplot2,
bayesplot and patchwork.

Set the working directory to the repository root and run the scripts
in numerical order (G01–G04).

Fitted models, analysis results and diagnostic figures are saved in
the output directory.
