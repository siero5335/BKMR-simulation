# BKMR simulation and MCMC diagnostics

Code and numerical results for the original BKMR simulation study and the additional analyses undertaken during the first and second manuscript revisions.

| Material | Location |
|---|---|
| Original simulation code | [`code/`](code/) |
| Original simulation results | [`results/`](results/) |
| First-revision analyses, lightweight results, and reproduction instructions | [`Rev1/`](Rev1/) |
| Second-revision post hoc beta-only re-tabulation | [`Rev2/`](Rev2/) |

The original design contains 431 tasks: 430 completed fits and one numerical non-completion (`balanced_bkmr_n320_varsel_false`, dataset seed 1825111885; task 174). Task-specific data, initialization, and sampler seeds are recorded in the task table; do not assume that a single set of seeds applies to every study bundle.

The primary diagnostic criterion requires all six monitored parameters (beta, lambda, and four r parameters) to meet R-hat <= 1.01, bulk-ESS >= 400, and tail-ESS >= 400. The revision analyses retain this criterion and the original task classifications.

## First revision

`Rev1/` contains additional beta estimand/MCSE summaries, all-observed-point h diagnostics, initialization and iteration-budget comparisons, numerical failure investigation, and supporting numerical checks. The README maps these materials to the Supplementary Information.

For a quick numerical check without MCMC, from the repository root:

```sh
python3 Rev1/code/verify_results.py
```

This requires Python 3.9+ and base R. Full refits require the recorded R packages and are explicitly invoked through the isolated-workspace runner described in [`Rev1/REPRODUCING.md`](Rev1/REPRODUCING.md).

No raw MCMC trajectories, fitted model objects, or manuscripts are included in the revision directory. The small simulated-data and initialization specifications are included; reruns generate their own trajectories locally. Published summary files remain separate from regenerated outputs.

## Second revision

[`Rev2/`](Rev2/) contains the post hoc re-tabulation of existing beta[1] estimation summaries by beta-only diagnostic status, with the supplied analysis script, CSV export wrapper, lightweight inputs, and revised table outputs. No new model fitting was performed; the original task totals and primary six-parameter classifications are unchanged.

```sh
Rscript Rev2/code/export_beta_only_tables.R
```

This requires only base R and regenerates the second-revision table outputs. See the [Rev2 README](Rev2/README.md) for interpretation and file provenance.
