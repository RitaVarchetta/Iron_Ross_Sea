# Bacterial iron-acquisition gene expression in the Ross Sea

R code to reproduce the figures and statistical analyses of: Interplay among iron speciation, phytoplankton and organic matter drive prokaryotic iron processing modes in Antarctic surface waters


## Repository structure

```
.
── R/
   ├── 00_setup.R                        shared paths, sample table, clusters, helpers
   ├── fig02_iron_categories.R
   ├── fig03_rda.R
   ├── fig04_environmental_fingerprint.R
   ├── fig05_lca_orders.R
   ├── fig06_ternary_mags.R
   ├── fig07_spearman_families.R
   ├── fig08_bubbleplot_pathways.R
   └── fig09_iron_investment.R

```

## Figures

| Figure | Script | Content |
|---|---|---|
| 2 | `fig02_iron_categories.R` | Summed TPM of iron transport, siderophore biosynthesis and iron storage genes per sample |
| 3 | `fig03_rda.R` | RDA of Hellinger-transformed iron-transport expression: variable selection (VIF < 10, forward selection with `ordiR2step`, Blanchet et al., 2008), final model DOC + *Corethron* + Fe′ + POC + log *K*′<sub>Fe′L</sub>, permutation tests, variance partitioning, PERMANOVA among clusters; Chl *a* and *Pseudo-nitzschia* fitted with `envfit` |
| 4 | `fig04_environmental_fingerprint.R` | Median z-scores of environmental variables per cluster; Mann–Whitney one-vs-rest tests; PERMANOVA |
| 5 | `fig05_lca_orders.R` | LCA taxonomic affiliation (order) of iron-uptake transcripts |
| 6 | `fig06_ternary_mags.R` | Ternary plot of MAG iron-gene expression among clusters; Kruskal–Wallis per MAG (BH) |
| 7 | `fig07_spearman_families.R` | Spearman correlations between family iron-uptake expression and environmental variables (BH) |
| 8 | `fig08_bubbleplot_pathways.R` | Iron-acquisition pathways per family and cluster (values in Table S3) |
| 9 | `fig09_iron_investment.R` | Iron-uptake investment index log2E per family; specific vs specific + non-specific systems |

## Requirements

R ≥ 4.2 with the following packages:

| Package | Used for |
|---|---|
| `tidyverse` (ggplot2 ≥ 3.4) | data handling and plotting |
| `vegan` (≥ 2.6) | RDA, `envfit`, `varpart`, `adonis2` |
| `ggrepel` (≥ 0.9) | non-overlapping labels |
| `patchwork` | multi-panel figures |

```r
install.packages(c("tidyverse", "vegan", "ggrepel", "patchwork"))
```

Figures are saved as vector PDF (`cairo_pdf`) and 600-dpi PNG/JPG at print size.


