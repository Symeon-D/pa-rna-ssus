# Pa-RNA-ssus

R Shiny app for RNA-seq analysis (counts, featureCounts/STAR, Salmon, pre-normalised tables) - QC, filtering,
normalization, batch/SVA, differential expression (limma-voom, edgeR, DESeq2), heatmaps and enrichment.

**Status: Phase 0 bootstrap.** This repository starts as a copy of Pro-teus (proteomics) at commit `bbf1820`.
Only branding and a heatmap reset fix have been changed so far; the analysis is still the proteomics pipeline.
See the migration plan for the phases (counts ingestion, filter/normalise, voom DE, SVA, edgeR/DESeq2, enrichment, polish).

## Run locally
```r
Rscript install_packages.R
shiny::runApp()
```
Folder layout: `app.R`, `parts/` (UI + server per tab; must NOT be named R/), `functions/`, `data/`.
