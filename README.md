# FDR-Bench

Benchmarking FDR-controlled variable-selection methods for high-dimensional proteomics survival analysis.

![Study design](Figure1.png)

## Overview

FDR-Bench compares four false-discovery-rate (FDR) control frameworks—knockoff (KO), multiple knockoff (MKO), data splitting (DS), and multiple data splitting (MDS)—when paired with six penalized Cox regression learners: Lasso, elastic net, adaptive Lasso, adaptive elastic net, MCP, and SCAD.

The simulations use an empirical protein covariance structure from the UK Biobank Pharma Proteomics Project and assess empirical FDR, power, and runtime across signal strengths, censoring rates, coefficient distributions, and survival-time distributions. The workflow also includes the UK Biobank real-data application.

## Repository contents

- `Benchmarking_Function_optimized.R` — Core FDR-control, penalized Cox, simulation, and evaluation functions.
- `Sim_Main.R` — Main simulation benchmarking workflow.
- `Sim_Figure2.3.R`, `Sim_Figure3.R`, `Sim_Figure4.R` — Scenario-specific simulation workflows used for the main figures.
- `Omic_real_New.R` — UK Biobank proteomics survival-analysis workflow.
- `Results_Figures.R` — Code for summarizing results and creating figures.
- `Figure1.png` — Study-design schematic.

## Methods

The benchmark evaluates FDR-controlled feature selection for right-censored survival outcomes. It contrasts knockoff and data-splitting frameworks, including multi-run extensions for more stable selection, with six sparse Cox learners. The primary metrics are empirical FDR, statistical power, and computational runtime.

## Installation

This project requires R (version 4.4 or later recommended) and the following packages:

```r
install.packages(c(
  "MASS", "Matrix", "mvtnorm", "survival", "ncvreg", "dplyr",
  "data.table", "knockoff", "glmnet", "ggplot2", "tidyr", "stringr",
  "ggh4x", "patchwork", "ggrepel", "ggpubr"
))
```

Load the core functions with:

```r
source("Benchmarking_Function_optimized.R")
```

## Running the analyses

1. Configure the input and output paths in the relevant script.
2. Provide the empirical protein covariance matrix and, for real-data analysis, the authorised UK Biobank proteomics and outcome files.
3. Run `Sim_Main.R` for the primary simulation benchmark or the figure-specific scripts for sensitivity analyses.
4. Run `Results_Figures.R` after the corresponding result files have been generated.

The bundled scripts contain environment-specific paths from the original analysis; replace these with your local paths before execution.

## Data availability

UK Biobank Pharma Proteomics Project data are not included in this repository and require authorised access. The code expects suitably processed proteomics inputs and a covariance matrix consistent with the study design.

## Citation

Please cite the accompanying manuscript, *A Comprehensive Comparison on FDR Control Variable Selection Methods for Proteomics Survival Data Analysis*, when using this code.
