# neffr

The R package **neffr** uses donor metadata to check whether patients and healthy donors can be compared within the same studies. The design checks run in R alone.

## Install

Run the following command in a terminal from the repository root with R 3.5 or later. Start R in the same directory for the examples.

```sh
R CMD INSTALL neff-r
```

## Check a donor table

[donors.csv](../example/donors.csv) contains 20 simulated donors. Study A includes healthy donors and donors with X. Study B includes donors with X and Y.

```r
library(neffr)
donors <- read.csv("example/donors.csv")
result <- neff_check(donors, source = "study", donor = "donor_id")
result[, c("disease", "neff_direct", "neff", "tier")]
```

| disease | neff_direct | neff | tier |
| --- | ---: | ---: | --- |
| X | 10 | 10 | limited |
| Y | 0 | 5 | confounded |

Only X has healthy controls in the same study. Y connects to healthy donors through X. That indirect path contributes to the graph estimate (`neff`) while the direct estimate (`neff_direct`) remains zero.

## Check individual cell types

The [lung atlas example](../demo/README.md) includes one row per pseudobulk sample. Each sample already contains at least 50 cells, so set `min_cells = 1` to count each available sample.

```r
library(neffr)
samples <- read.csv("demo/lung_macrophage_samples.csv")
units <- neff_units(samples, source = "source", cell_type = "cell_type",
                    tissue = "tissue", min_cells = 1)
subset(units, disease == "COVID-19", select = c(cell_type, neff_direct, design_tier))
```

| Cell type | Direct effective sample size | Design tier |
| --- | ---: | --- |
| Alveolar macrophage | 6.9 | limited |
| Classical monocyte | 0.0 | confounded |

## Functions

| Function | Purpose |
| --- | --- |
| `neff_check()` | Check each disease across the donor table. |
| `neff_units()` | Repeat the check by tissue and cell type. |
| `multi_source_donors()` | Identify donors recorded in more than one source. |
| `donor_table()` and `design_graph()` | Build the donor count table and calculate connectivity and effective sample size. |
| `neff_python()` | Run the separately installed Python commands from R. |

For expression analyses, [install the Python package](../README.md#install) and make sure the `neff` executable is on your `PATH`. Use `neff_python(c("estimate", "--help"))` to see the arguments for estimating disease effects.
