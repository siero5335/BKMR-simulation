# Second revision: beta[1]-only diagnostic classification

This directory contains the post hoc descriptive re-tabulation added in the second manuscript revision, reported in Supplementary Information Section 4 and Supplemental Table 4.1. It uses existing per-task summaries; no new MCMC fitting was performed. The original 431-task design and six-parameter primary diagnostic criterion remain unchanged.

## Reproduce the results

From the repository root, using base R (no additional packages):

```sh
Rscript Rev2/code/export_beta_only_tables.R
```

The wrapper resolves paths relative to its location and can also be invoked by absolute path from another directory. It runs the unchanged supplied `beta_accuracy_by_beta_only_status.R`, verifies the stored beta-only flags and the nine archived primary-status rows, and regenerates three CSVs in `Rev2/tables/`. This is a short summary-data calculation; raw draws and fitted objects are not needed.

To run only the supplied analysis and print its results without exporting CSVs:

```sh
Rscript Rev2/code/beta_accuracy_by_beta_only_status.R Rev2/coauthor_additions/beta_estimand_by_task.csv
```

## Files

| File | Purpose |
|---|---|
| `code/beta_accuracy_by_beta_only_status.R` | Supplied analysis script, unchanged |
| `code/export_beta_only_tables.R` | Validation and CSV export wrapper used for Supplementary Data |
| `coauthor_additions/beta_estimand_by_task.csv` | Existing summaries for 149 completed fits: 50, 50, and 49 at n = 80, 160, and 320 |
| `coauthor_additions/beta_estimand_by_n_and_primary_status.csv` | Archived primary-status summary for validation |
| `tables/beta_performance_original_primary.csv` | Original nine-row estimation-performance table |
| `tables/beta_performance.csv` | Nine original rows plus six beta-only rows, with explicit diagnostic scope/status |
| `tables/beta_performance_by_beta_only_status.csv` | Six beta-only rows alone |
| `tables/beta_only_nonpass_n320.csv` | Stored task-level summaries for the three beta-only non-pass fits at n = 320 |

The file layout and CSV contents match the revised Supplementary Data. The inputs are retained here to make this small re-tabulation self-contained. Original simulation code, results, and first-revision materials remain in `../code/`, `../results/`, and `../Rev1/`.

## Interpretation

Beta-only pass requires beta[1] alone to satisfy rank-normalized R-hat <= 1.01, bulk-ESS >= 400, and tail-ESS >= 400. It complements rather than replaces the primary criterion across all six monitored parameters. Pass/non-pass counts are 27/23, 44/6, and 46/3 at n = 80, 160, and 320, respectively. The single numerical non-completion at n = 320 is excluded from the 149 completed fits.

This classification is post hoc. Non-pass groups have larger bias and RMSE at each sample size, but the small groups (especially three non-pass fits at n = 320) limit interpretation. The comparison does not isolate a causal effect of Monte Carlo error or validate inference from non-pass fits. Simulation standard errors of bias and Wilson intervals for coverage describe across-dataset uncertainty, not within-chain MCMC MCSEs. The primary and beta-only classifications overlap and must not be counted as independent observations.

No raw draws, fitted objects, or manuscript files are included.
