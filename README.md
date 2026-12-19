# Kidney transplant evaluation projection (Kenya)

Bayesian projection of how many living kidney **donors** and **recipients** must be evaluated to reach an annual transplant target (default 100), modelled separately.

## Why donors and recipients are separate
- KNH 2010-2014 (Muturi et al., 2017): 118 donors evaluated, 101 donated. This is donor data.
- SHA programme: 70 recipients evaluated, 44 approved. This is recipient data and is never used to update the donor rate.

## Quick start
```r
setwd("path/to/kidney-transplant-projection")   # repository root
source("R/kidney_transplant_projection.R")
```
Requires R packages: dplyr, tidyr, ggplot2, gridExtra.

## Updating when new data arrives (no code edits)
Edit `data/kidney_transplant_evaluation_cohorts.csv` and re-run.

| column | meaning |
|---|---|
| cohort_id | unique label |
| role | `donor` or `recipient` |
| group | `historical` (down-weighted by delta) or `current` (full weight) |
| period, source, notes | descriptive |
| evaluated | people evaluated (cumulative for that cohort) |
| completed | donors who donated / recipients approved and transplanted |

Rows are summed, so never enter the same patients in two rows. The script validates the file and stops with a clear error if it is malformed.

## Outputs (`outputs/`, dated)
- `donor_recipient_estimates_95CrI_<date>.csv` - headline table: conversion rates, **average number evaluated per transplant (per recipient)**, and total evaluations needed, all with 95% credible intervals
- `table1_evaluations_needed_*.csv`, `table2_cleared_by_pool_*.csv`
- `donor_delta_sensitivity_*.csv`
- `diagnostics_summary_*.csv` and `diagnostic_plots_*.png` (posterior predictive check, MCSE, delta sensitivity, prior-data conflict once SHA donor data exist)
- `projection_plots_*.png`
- `run_history.csv` - one row per day, so estimates can be tracked over time

## Method
Beta posteriors for the conversion rate, Negative-Binomial projection for evaluations needed to reach the target, Beta-Binomial for the number cleared from a fixed pool. Historical donor data are discounted by a power prior (delta = 0.50). Seed fixed (2026) for reproducibility.
