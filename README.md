# Pa-RNA-ssus

R Shiny app for RNA-seq analysis, the sibling of Pro-teus. It reuses the Pro-teus interface and
adds count-based statistics.

## Workflow (tabs)
1. **Data** - upload and inspect: raw count table, featureCounts, STAR `ReadsPerGene`, Salmon (zip of the per-sample folders
   with `quant.sf`; tximport; genes annotated from a GENCODE release that is downloaded once and cached; the Salmon QC files
   feed the mapping-rate / fragment-length plots) or a pre-normalised table. Organisms: human, mouse, rat, C. elegans.
   Expression columns are matched to the sample sheet automatically (generic rules).
2. **QC, filter & normalize** - count QC plots, PCA, outlier detection (VST, PCA,
   robust Mahalanobis distance, chi-square cut-off), `filterByExpr`; TMM, RLE, upper quartile, median-of-ratios, VST, rlog.
3. **Batch & SVA** - sva / svaseq, RUVg / RUVs / RUVr, batch-effect check with limma or ComBat-seq.
4. **Differential analysis** - limma-voom, edgeR quasi-likelihood or DESeq2 (limma-trend for pre-normalised tables);
   contrasts, joint F-tests (DESeq2: likelihood-ratio test), volcano + MA plots, dispersion plot, Venn, subsets.
5. **Heatmap**.
6. **Pathway enrichment** - ORA with the eight methods of Flame (g:Profiler, GeneCodis, clusterProfiler, Enrichr, STRING, PANTHER, WebGestalt, Reactome; all run inside the app) on many
   annotation sources (GO, KEGG, Reactome, WikiPathways, MSigDB collections, HPO, MGI, OMIM, CORUM, compartments, tissues, diseases, cell-type markers, protein domains, drugs,
   transcription-factor and miRNA targets, your own GMT file); each method offers only the sources it really has (table below); rrvgo simplification for GO sources.
   GSEA (fgsea, clusterProfiler) on GO, MSigDB collections or your own sets; filters, redundancy removal, NES, dot, Manhattan and running-score plots.
   The genes tested in the differential analysis are the background wherever the method allows it; the GSEA ranking is the engine's own statistic.
   **Flame** (optional module): sends gene sets and ranked lists to a workspace on <https://flame-enrich.org>, can start the enrichment tools there and opens the workspace.

The **Report** button (bottom right) downloads a Markdown file with the data, processing, engine, contrasts, package
versions, all app settings and `sessionInfo()`.

## Run locally
```r
Rscript install_packages.R
shiny::runApp()
```
Folder layout: `app.R`, `parts/` (UI + server per tab; must NOT be named R/), `functions/`, `data/`, `tests/`.

## Flame
`FLAME_SERVER` (optional): address of a self-hosted Flame (default `https://flame-enrich.org`), e.g. `http://127.0.0.1:8000`. The Flame module needs no token;
it talks to the public Flame REST API (`/api/v1`) from the app server, so the server needs outbound internet access.

## Enrichment sources
The offline methods (clusterProfiler, GSEA) read GO from the organism database and MSigDB from the `msigdbr` package (it downloads its data from Zenodo on first use and caches it).
Enrichr, STRING, PANTHER, WebGestalt, Reactome, g:Profiler and GeneCodis are web services, so the server needs outbound internet access.
A method skips every source it does not offer (the sidebar and the log say so). The method table is `ORA_METHODS` in `functions/ora_engines.R`, the sources are in `functions/genesets.R`.
GeneCodis and WebGestalt differ by organism (`GENECODIS_ORG_DBS`, `WEBGESTALT_ORG_SRC`: HPO, OMIM, disease and drug sets are human only). Enrichr and Reactome have no custom background,
PANTHER takes the background only when it is short, STRING maps the genes first (one call per second; slow for thousands of genes).

## Deployment (Posit Connect Cloud)
Regenerate `manifest.json` with `source("make_manifest.R")` after changing packages or adding / editing files (it records every file with its checksum, so run it last, right before the commit),
commit, and redeploy from GitHub. `make_manifest.R` also checks that every package the code uses is in the manifest. Packages that are only loaded by name at run time go into `deps.R`.

## Gene annotation for Salmon (GENCODE)
Transcript-to-gene tables are bundled in `data/annotation/gencode_<organism>_<release>.tsv.gz` (about 1 MB each; nothing is downloaded by the app).
The app picks the release that annotates most of your reads ("auto") or the one you choose. To add a release, make the table once from its
GENCODE gtf (comprehensive annotation, CHR: `gencode.v<release>.annotation.gtf.gz`) and commit the result:
```r
source("functions/read_salmon.R")
build_gencode_annotation("path/to/gencode.vM39.annotation.gtf.gz", "mouse", "M39")
```
