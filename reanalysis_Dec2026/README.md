# Reanalysis, December 2026

Analyses and figures for the revised grunter gut microbiome manuscript. They replace the earlier sample-level ANOVA, E-PGLS, lambda and BM/OU analyses in this repository.

## Run

From the root of the repository:

```bash
Rscript reanalysis_Dec2026/grunter_reanalysis.R
python3 reanalysis_Dec2026/figures.py reanalysis_Dec2026/output reanalysis_Dec2026/figures
```

Run with R 4.6.2 (vegan 2.7.5, MCMCglmm 2.36, lmerTest 3.2.1, ape 5.8.1, lme4, coda) and Python 3 (numpy, matplotlib).

## Contents

- `grunter_reanalysis.R`: all statistics
- `figures.py`: Figures 1 to 6
- `output/RESULTS.txt`: full results, plus CSV files for tables and figures
- `figures/`: Figures 1 to 6 and S1 (S1 was drawn separately from the counts in `output/venn_counts.csv`)

## What changed

- **Rarefaction:** diversity and Bray-Curtis dissimilarity are calculated on each of 100 draws (6,700 reads) and then averaged. `OTU_filtered_plus_rarefied.tsv` averages the draws and rounds them, which biases Chao1, so it is not used here.
- **Gut region:** tested within fish.
- **Taxonomic groups:** ASVs are grouped by genus, or by the lowest resolved rank within the same lineage, so unrelated "uncultured" lineages are not pooled (112 groups tested).
- **Diet:** tested among species, with the same weight for each species (results weighted by fish are also printed).
- **Alpha diversity:** Bayesian phylogenetic mixed models with phylogeny, species, collection site and fish as random effects.
- **Sites:** the ten localities in Table S1. The two Burdekin River localities are kept separate.

The code was written with AI assistance (Claude) and is pending review by the authors.
