# neff: effective sample size

**neff** assesses whether affected and healthy donors can be compared within the same studies, laboratories or batches. It estimates the effective sample size of each disease comparison in an integrated expression atlas and flags confounding by source.

Use donor metadata to check the design. Add expression data to estimate disease effects, compare cell types within donors or evaluate batch correction.

## Install

From the Python package directory, run `python -m pip install .` with Python 3.9 or later. For scVI correction, run `python -m pip install ".[dl]"`.

## Commands

| Command | Input | What it does |
| --- | --- | --- |
| `neff check` | Donor or cell metadata | Reports effective sample sizes and design tiers. Flags comparisons that depend on one donor. |
| `neff estimate` | Donor pseudobulk counts and sample metadata | Compares gene expression estimates with and without adjustment for source. |
| `neff calibrate` | Donor pseudobulk counts and sample metadata | Checks agreement across sources. For confounded comparisons with sufficient controls, calibrates gene statistics against differences between healthy donor groups. |
| `neff markers` | Pseudobulk counts by donor and cell type | Estimates marker differences between cell types within the same donors. |
| `neff evaluate` | Original and corrected pseudobulk data | Uses held-out healthy donors to measure residual source effects and, where a reference is available, agreement with the within-source disease estimate. |
| `neff correct` | Single-cell counts in H5AD format | Runs scVI and evaluates the correction after checking donor counts and user-specified protocol matches. |
| `neff selftest` | No input files | Checks the installation against simulated data with known results. |

A source is a study, laboratory or batch. Pseudobulk counts are gene counts summed across cells from the same donor within a cell type.

## Check a donor table

For a CSV file with columns `donor_id`, `disease` and `study`, run `neff check donors.csv --batch study`. The default control label is `normal`. Use `--normal` to specify another label.

Run `neff --help` for all commands and `neff check --help` for input options.
