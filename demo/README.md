# Human Lung Cell Atlas example

Can we compare donors with COVID-19 and healthy donors within the same study? In this subset, the answer depends on the cell type.

## Data

These files are derived from the extended [Human Lung Cell Atlas](https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293) ([Sikkema et al., 2023](https://doi.org/10.1038/s41591-023-02327-2)). The CELLxGENE dataset version is `5f863718-02a6-46cb-83e7-52be988b915b`. The source data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) through [CELLxGENE Discover](https://cellxgene.cziscience.com/docs/032__Contribute%20and%20Publish%20Data).

| File | Contents |
| --- | --- |
| [lung_donors.csv](lung_donors.csv) | 484 donors from 35 studies, one row per donor |
| [lung_macrophage_samples.csv](lung_macrophage_samples.csv) | 363 lung samples from 232 donors, covering alveolar macrophages and classical monocytes |
| [lung_macrophage_pseudobulk.tsv.gz](lung_macrophage_pseudobulk.tsv.gz) | Raw counts summed across cells for each sample, with 3,000 genes in columns |

Donor IDs have been recoded consistently across both tables. Use the donor table for the atlas-wide check. Match matrix rows to the sample table by `sample`. Keep the sample-level disease labels when analysing expression. Two donors (`D0309` and `D0313`) have at least one sample whose label differs from the donor table.

## Run

After [installation](../README.md#install), run these commands from the `demo` directory. Each Python command took 1–2 seconds on our test machine using the CPU. Leave the matrix compressed.

### 1. Check the design

```sh
neff check lung_donors.csv --batch study
neff check lung_macrophage_samples.csv --donor donor --batch source --cell-type cell_type --json design.json
```

The full donor table gives a direct effective sample size of 9.0 for COVID-19. The second command summarises the subset. In `design.json`, the two COVID-19 entries under `per_unit` show how the design differs by cell type.

| Cell type | Direct effective sample size | Design tier |
| --- | ---: | --- |
| Alveolar macrophage | 6.9 | limited |
| Classical monocyte | 0.0 | confounded |

One study contributes four affected and three healthy donors with alveolar macrophages. For classical monocytes, no study contributes both groups.

[Run the cell-type check in R](../neff-r/README.md#check-individual-cell-types)

### 2. Estimate and calibrate disease effects

```sh
neff estimate lung_macrophage_pseudobulk.tsv.gz lung_macrophage_samples.csv --disease "COVID-19" --source source --cell-type cell_type --genes-out estimates.tsv
neff calibrate lung_macrophage_pseudobulk.tsv.gz lung_macrophage_samples.csv --disease "COVID-19" --source source --cell-type cell_type --tissue tissue --genes-out calibrated.tsv
```

`estimates.tsv` contains within-study estimates for alveolar macrophages. For classical monocytes, `calibrated.tsv` contains exploratory statistics based on differences between healthy donors across studies. Each file has 3,000 gene rows.

### 3. Compare cell types within donors

```sh
neff markers lung_macrophage_pseudobulk.tsv.gz lung_macrophage_samples.csv --source source --cell-type cell_type --genes-out markers.tsv
```

The two cell types occur together in 130 donors. The output contains 3,000 genes in each comparison direction.

The results apply to this subset. Testing agreement across studies in the full atlas can change the final tier.
