# Pa-RNA-ssus

R Shiny app for RNA-seq analysis, the sibling of Pro-teus (proteomics). It reuses the Pro-teus interface and
adds count-based statistics.

## Workflow (tabs)
1. **Data** - upload and inspect: raw count table, featureCounts, STAR `ReadsPerGene`, Salmon (zip of the per-sample folders
   with `quant.sf`; tximport; genes annotated from a GENCODE release that is downloaded once and cached; the Salmon QC files
   feed the mapping-rate / fragment-length plots) or a pre-normalised table. Organisms: human, mouse, rat, C. elegans.
   Expression columns are matched to the sample sheet automatically (generic rules).
2. **QC, filter & normalize** - count QC plots, PCA on the top N variable genes (default 500), outlier detection (VST, PCA,
   robust Mahalanobis distance with `rrcov::CovMcd`, chi-square cut-off), `filterByExpr`; TMM, RLE, upper quartile, median-of-ratios, VST, rlog.
3. **Batch & SVA** - sva / svaseq, RUVg / RUVs / RUVr, batch-effect check with limma or ComBat-seq.
4. **Differential analysis** - limma-voom, edgeR quasi-likelihood or DESeq2 (limma-trend for pre-normalised tables);
   contrasts, joint F-tests (DESeq2: likelihood-ratio test), volcano + MA plots, dispersion plot, Venn, subsets.
5. **Heatmap**.
6. **Pathway enrichment** - ORA (gProfiler, GeneCodis, clusterProfiler, with rrvgo simplification) and GSEA (fgsea),
   with the genes tested in the differential analysis as background; the GSEA ranking is the engine's own statistic.

The **Report** button (bottom right) downloads a Markdown file with the data, processing, engine, contrasts, package
versions, all app settings and `sessionInfo()`.

## Run locally
```r
Rscript install_packages.R
shiny::runApp()
```
Folder layout: `app.R`, `parts/` (UI + server per tab; must NOT be named R/), `functions/`, `data/`, `tests/`.

## Tests
```r
testthat::test_dir("tests/testthat")
```

## Deployment (Posit Connect Cloud)
Run `source("make_manifest.R")` after any dependency change (lists packages through `deps.R`), then commit `manifest.json`.
