# neff: effective sample size

Integrated expression atlases often bring together patients from one study and healthy donors from others. Differences between studies can then obscure the disease effect. **neff** uses the donor table to identify which diseases have controls within the same study and to estimate the precision of each comparison.

![A donor table links diseases to studies and distinguishes direct, indirect and disconnected comparisons.](assets/design.png)

## Install

```sh
# Python 3.9+
python -m pip install neff

# Additional dependencies for scVI
python -m pip install "neff[dl]"
```

## Check the demo atlas

```sh
neff check demo/lung_donors.csv --batch study
```

The COVID-19 comparison is graded `limited` across the atlas. The [cell-type analysis](demo/README.md) shows why the choice of cell type matters. The direct effective sample size is 6.9 for alveolar macrophages and 0 for classical monocytes.

## Python commands

| Command | Purpose |
| --- | --- |
| `neff check` | Check the study design and estimate effective sample size. |
| `neff estimate` | Estimate gene expression differences within studies. |
| `neff calibrate` | Assess agreement across studies and calibrate confounded comparisons using healthy donors. |
| `neff markers` | Compare cell types within the same donors. |
| `neff evaluate` | Measure how batch correction affects study and disease signals. |
| `neff correct` | Run and evaluate scVI correction. |
| `neff selftest` | Test the installation with simulated data. |
| `neff --help` | List commands. |
| `neff check --help` | Show options for `check`. |

[Python documentation](neff-python/README.md) · [R installation and examples](neff-r/README.md) · [MIT licence](LICENSE)

## Contact

For questions about the software or analyses, please contact Ya-Bing Yang (yangyabing111@163.com).
