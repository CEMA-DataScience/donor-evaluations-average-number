# Donor and recipient evaluations for kidney transplant in Kenya

This project estimates how many living kidney donors and recipients have to be evaluated to reach a given number of transplants a year. Donors and recipients are modelled separately.

## Why they are separate
- KNH, 2010-2014 (Muturi et al., 2017): 118 donors evaluated, 101 went on to donate. This is donor data.
- SHA programme: 70 recipients evaluated, 44 approved. This is recipient data. It tells us nothing about donors, so it is not used for the donor rate.

## Main results (current data)
| | Average evaluated per transplant | 95% interval |
|---|---|---|
| Donors, per recipient transplanted | 1.21 | 1.07 - 1.42 |
| Recipients | 1.61 | 1.31 - 2.02 |

Donors are screened one at a time until one passes, so the number screened for a single recipient follows a geometric distribution. With the current data:

| Donors evaluated for one recipient | Share of recipients (95% interval) |
|---|---|
| 1 | 83.0% (72.7 - 91.3) |
| 2 | 13.9% (8.0 - 19.9) |
| 3 | 2.5% (0.7 - 5.4) |
| 4 or more | 0.6% (0.1 - 2.0) |

The donor data are the KNH 2010-2014 cohort (118 evaluated, 101 donated) plus the 2024 KNH laparoscopic case, where 3 donors were screened for one recipient and 1 passed. That single case is a very small sample and is flagged as such in the data file. SHA donor evaluation counts, once available, should be added as a current donor row.

The scenario table covers 40 to 150 recipients transplanted per year, in steps of 10. For 100 transplants a year, about 121 donors and 161 recipients need to be evaluated.

## Running it
```r
setwd("path/to/donor-evaluations-average-number")   # the repository folder
source("R/kidney_transplant_projection.R")
```
Needs the R packages dplyr, tidyr, ggplot2 and gridExtra.

## Adding new data
Edit `data/kidney_transplant_evaluation_cohorts.csv` and run the script again. No code changes are needed.

| column | meaning |
|---|---|
| cohort_id | a unique label |
| role | `donor` or `recipient` |
| group | `historical` (counted at half weight) or `current` (full weight) |
| period, source, notes | descriptive |
| evaluated | people evaluated (running total for that cohort) |
| completed | donors who donated, or recipients approved and transplanted |

Rows are added together, so do not enter the same patients twice. The script checks the file and stops with a clear message if something is wrong.

To change the scenarios, edit `scenario_transplants` near the top of the script.

## What gets saved (`outputs/`, dated)
- `donor_recipient_estimates_95CrI_*.csv`: conversion rates, average evaluated per transplant and total evaluations needed, with 95% intervals
- `scenarios_40_to_150_transplants_per_year_*.csv` and `.png`: donors and recipients to evaluate for each yearly volume
- `donors_evaluated_per_recipient_distribution_*.csv`: chance of needing 1, 2, 3 or 4+ donors for one recipient
- `table1_evaluations_needed_*.csv`, `table2_cleared_by_pool_*.csv`, `donor_delta_sensitivity_*.csv`
- `diagnostics_summary_*.csv` and `diagnostic_plots_*.png`
- `projection_plots_*.png`
- `run_history.csv`: one row per day so changes over time can be followed

## Method in brief
The conversion rate has a Beta posterior. The number of evaluations needed to reach a transplant target follows a negative binomial, and the number cleared from a fixed pool follows a beta-binomial. The older KNH donor data are given half weight so the estimate can move as current data arrive. The random seed is fixed (2026), so results can be reproduced.
