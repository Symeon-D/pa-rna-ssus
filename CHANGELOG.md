# Changelog

## Deployment (ported from Pro-teus f971e89)
- `make_manifest.R` now checks every package the code uses (read from the code: `library` / `require` / `requireNamespace` / `pkg::fun`, plus the species databases) against
  `manifest.json`, instead of a fixed list that did not know `msigdbr`; `deps.R` also lists `BiocParallel`. The manifest records every file with its checksum, so it must be regenerated last, right before the commit.

## More enrichment methods and gene-set sources (ported from Pro-teus commit 3303e7c; not yet run in R)
- **ORA, eight methods = the eight tools of Flame:** g:Profiler, GeneCodis, clusterProfiler plus **Enrichr**, **STRING**, **PANTHER**, **WebGestalt** and **Reactome**, all native
  (they do not need Flame). Every method writes the same result table, so quick view, multi-cluster plot, rrvgo and the downloads work for all of them.
- **Annotation sources instead of three ontologies**, per method as the services offer them: every method runs only the sources it has, the others are skipped and the sidebar says which.
  clusterProfiler reads every MSigDB collection (`msigdbr`) and your own GMT file; rrvgo / clusterProfiler simplification apply to GO sources only.
  GeneCodis and WebGestalt follow their per-organism database lists.
- **GSEA on the same collections:** fgsea and clusterProfiler GSEA run on GO, any MSigDB collection or a GMT file (several at once); Jaccard redundancy removal works for every source,
  rrvgo / simplify for GO; the running-score plot reads the sets of the chosen source.
- **Fix: the ORA pipeline saved no PNG plots** (`GO_plot_wrapper()` called an older version of `my_custom_gpro_dotplot()`); it now calls the current one, keeps the top N terms itself
  and sets the figure height from the wrapped term labels.
- Flame module: `FLAME_SOURCES` refreshed (snapshot of Flame 3.0, 2026-12-08).
- New files: `functions/genesets.R` (source registry, MSigDB / GMT loaders), `functions/ora_engines.R` (engines, web clients, method table). New package: `msigdbr`
  (`manifest.json` must be regenerated). Differences from Pro-teus: no UniProt id type, user agent `Pa-RNA-ssus`. The live tests listed in the Pro-teus changelog were run there, not here.

## Flame connection (ported from Pro-teus; not yet run in R)
- **Flame module** (tab 6, tick *Flame (web tool)*): sends gene sets (up / down, Venn regions, heatmap clusters, custom sets) and the ranked lists of the
  contrasts (limma moderated t, edgeR signed sqrt(F), DESeq2 Wald) to a new workspace on <https://flame-enrich.org> through its REST API, optionally starts
  the chosen tools (g:Profiler, clusterProfiler, Enrichr, WebGestalt, PANTHER, GeneCodis, STRING, Reactome; GSEA through clusterProfiler) and opens the workspace
  in a new tab. The genes tested in the differential analysis can go along as background. Gene ids (SYMBOL / ENSEMBL / ENTREZ) map to the Flame id formats.
  The *Flame* tab shows the lists sent, the workspace link and the state of the runs (polled until they finish); tools Flame cannot run (organism, list size) are reported there.
- No token needed. `FLAME_SERVER` points to a self-hosted Flame. New files: `functions/flame.R`, `parts/server_flame.R`, `parts/ui_flame.R`.
- `gsea_rankings()` (`parts/server_gsea.R`) is now shared by GSEA and Flame (the ranking code moved out of the *Run GSEA* handler, behaviour unchanged).
- Differences from Pro-teus: gene ids instead of UniProt (no UniProt id type), background list named "tested genes".

- Mouse GENCODE M39 annotation added (from the chr_patch_hapl_scaff gff3): it covers 100% of the reads and all 480,180 transcripts of the first Salmon sample. The builder reads gtf and gff3.
- Fix: running both SV estimators failed when one found no SV (`cbind(NULL, data.frame)`); engine help text under the engine selector removed.
## Revision after first use (unreleased, not yet run)
- Tab 1 is only for upload and inspection; QC plots and outlier detection moved to tab 2 (QC, filter & normalize).
- Salmon: the GENCODE annotation is bundled with the app (`data/annotation/*.tsv.gz`, built from the gtf with `build_gencode_annotation()`; M29 mouse included); the best-matching release is chosen automatically and the share of reads that fall in annotated transcripts is reported. It gives the transcript-to-gene map and the gene symbols. The local-folder input was removed.
- Expression column names are matched to the sample sheet automatically (`functions/sample_match.R`), e.g. `I01M_ZKRN..._L3` -> `I01M`; the best matching sheet column becomes the sample-name column.
- Demo data switches the input type to counts. Density legends of the count plots show lines instead of empty boxes.
- SVA: both number-of-SV estimators can be ticked and run one after the other (SVs get the estimator as suffix).
- Post-correction check: the 'after' variance partitioning now uses the corrected data (it used the uncorrected matrix, so the numbers did not change).
- DE tab: test options per engine (limma eBayes / treat, edgeR QL F-test / glmTreat, none for DESeq2); trend shown disabled for voom, hidden for edgeR / DESeq2;
  DESeq2 joint F-tests use the likelihood-ratio test; dispersion plot beside the table of significant genes; MA plot under each volcano with the same labels and buttons;
  the model line shows only what the engine has. Report button removed for now.
## Hide genes and samples (ported from Pro-teus)
- Eye icon at the start of every row of the *Expression data* table hides that gene (rRNA, mitochondrial, spike-ins ...): the raw counts lose the row, so library
  sizes, filtering, normalization and statistics never see it. Eye icon in *Sample info* removes / restores a sample (replaces the selection box).
  Changing either resets filter, normalization and results. Also ported: sparse "NaN" sample columns on import, and gene-name fallbacks for rows without a name.

## Phase 7 - polish (unreleased, not yet run)
- "Report" button: Markdown methods report (`functions/session_report.R`, `parts/server_report.R`).
- README rewritten; `make_manifest.R` checks the RNA-seq packages. `manifest.json` must be regenerated on a machine with R.

## Phase 6 - enrichment (unreleased, not yet run)
- Organism list comes from the registry (`functions/organisms.R`) and follows the Data tab; rrvgo / gProfiler use the registry too.
- Gene id type (SYMBOL / ENSEMBL / ENTREZ) is detected from the row names, can be overridden, and is passed to ORA and GSEA
  (`keyType`, GO sets built in the same id type, Ensembl versions stripped).
- Background defaults to the genes tested in the differential analysis (not the whole genome).
- GSEA works for every engine: limma moderated t, edgeR signed sqrt(F), DESeq2 Wald (`stats_list` in `run_fgsea()`).
- GeneCodis kept (restored after being removed by mistake); its organism name now comes from the registry.

## Phase 5 - edgeR and DESeq2 engines (unreleased, not yet run)
- Engine selector in the DE tab for count inputs: limma-voom, edgeR quasi-likelihood (glmQLFit / glmQLFTest, glmTreat, F-tests)
  and DESeq2 (Wald, optional ashr / normal shrinkage, treat = lfcThreshold). `run_de_engine()` in `functions/de_engines.R`
  returns the same result shape for all of them, so volcano, Venn, subsets, gene plots, heatmap and enrichment keep working.
- Options only an engine supports are hidden: replicate blocking, sample weights, trend and decideTests method (limma);
  robust (limma / edgeR); shrinkage (DESeq2). DESeq2 has no F-tests (an error says so).
- New "MA & dispersion" sub-tab: MA plot per contrast plus the voom trend, edgeR BCV or DESeq2 dispersion plot.
- GSEA still needs a limma result (ranking by edgeR / DESeq2 statistics follows with the enrichment step).

## Phase 4 - batch & SVA for counts (unreleased, not yet run)
- Surrogate variables from raw counts: `svaseq`, RUVg (empirical negative controls), RUVs (replicate groups), RUVr (residuals),
  next to `sva` on the normalized log values. They return the same SV table, so choosing SVs for the DE design works as before.
- Post-correction check: limma removeBatchEffect (as before) or ComBat-seq (adjusted counts, shown as log2 CPM) with before/after PCA,
  PC-covariate correlations and variance partitioning. ComBat-seq is for visualisation; the DE design should hold the batch.
- Fixed "Skip to differential analysis" (tab renamed in Phase 2); removed leftover imputation/protein wording.

## Phase 3 - limma-voom differential expression (unreleased, not yet run)
- With count inputs the DE tab fits limma-voom on the filtered raw counts using the normalization factors of tab 2
  (TMM when a DESeq2-style method was chosen); sample quality weights = voomWithQualityWeights; technical replicates =
  voom + duplicateCorrelation (two passes). `trend` defaults to FALSE for voom. A pre-normalised table uses limma-trend.
- The result keeps the proteomics shape (`tops`, `dt`, `fit`, `weights`, F-tests), so volcano, Venn, subsets, gene plots,
  heatmap and enrichment work unchanged. The internal feature column is still called `Protein` (shown as the gene column).
- Wording changed from proteins to genes in the DE tab.

## Phase 2 - filter & normalize (unreleased, not yet run)
- Tab 2 "Filter & normalize": low-count filter (edgeR filterByExpr, live preview of kept genes) and normalization
  (TMM, RLE, upper quartile, median-of-ratios, VST, rlog, none) with RLE / density before-after plots and a factors table.
  Raw counts are never modified; later DE engines will use the filtered counts plus these factors.
- Imputation tab and NormalyzerDE removed (with the imputers, `qc_normalization_need`, missing-value filter); legacy proteomics input removed.
- Tabs renumbered (3 Batch & SVA, 4 Differential analysis, 5 Heatmap, 6 Pathway enrichment).
- SVA messages still mention imputation (cosmetic, to be reworded).

## Phase 1 - counts ingestion (unreleased, not yet run)
- Data tab: *Input type* selector - count table, featureCounts, STAR ReadsPerGene files, Salmon (zip of the sample
  folders, or a local folder when running locally), pre-normalised table, and the legacy proteomics table.
- Organism registry (human, mouse, rat, C. elegans) and optional Ensembl/Entrez -> symbol conversion (`functions/organisms.R`).
- Salmon reader (`functions/read_salmon.R`): finds every `quant.sf`, tximport to genes (uploaded tx2gene, `quant.genes.sf`, or OrgDb),
  and reads the optional QC files (mapping rate, library type, fragment lengths, versions/index hash, options, log warnings).
  A draft sample sheet is created from them.
- Count QC plots (library size, detected genes, count density, sample correlation, mean-variance, Salmon mapping/fragment length).
- PCA uses the 500 most variable genes by default (editable: *Top variable genes for PCA*).
- Outlier detection (VST -> PCA -> robust Mahalanobis, `functions/pca_outliers.R`) replaces the pmartR rMd filter; pmartR removed.
- Heatmap auto-fit state is reset when new data is loaded (Phase 0).
- Downstream tabs still run on log2 CPM of the counts; filtering/normalization/imputation tabs are unchanged (Phase 2).
- Tests: `tests/testthat/test-phase1.R`.

## Phase 0
Copy of Pro-teus at commit `bbf1820` with new branding.

### Round 3
- Salmon files are read once; the options (genes/transcripts, annotation, release, tx2gene) re-summarise the loaded data. The re-read button is gone. Transcript versions are also stripped from the tx2gene table.
- Expression table shows the 3000 most expressed genes (no more DT size warning).
- Sample-sheet QC (percentages with 3 MAD flags, read funnel, depth vs counted reads); empty Salmon QC cells are hidden.
- QC plots tab now holds the density and RLE plots of the current data; the Filtering and Normalization diagnostics tabs are removed.
- Filter: DESeq2-style option (count >= N in the smallest group size).
- SVA: numeric covariates are z-scored, collinear null models are reported, job errors show the real error line.
- Empty fold change = 1; `plot_ma` no longer fails on NA; heatmap opens on the selected gene sets.

### Round 4
- DE: option "Omnibus LRT first, then Wald post-hoc" (limma/edgeR: omnibus F-test): an omnibus test over all contrasts is listed first; optional gating of the post-hoc calls to omnibus-significant genes (the workflow of the Tau22 report).
- Sample info: reorderable group table (also orders the groups of the heatmap). QC plot options: button "Order samples by group" (default: file order).
- Filter default is the DESeq2 recipe; fixed seed 1999 (the seed input is gone); the non-integer warning is skipped for Salmon; DT size warning threshold raised.
- Removed two help texts in the Data tab.

### Round 5
- Expression table is server-side (no size warning, no row cap); the eye icons send the gene name and the page is redrawn in place.
- Filter method renamed DESeq2 with a plain explanation; QC sample order is a dropdown (group order default / file order).
- DESeq2: fold change either inside the test (lfcThreshold) or applied after it (default); notes on untested genes (NA adjusted p) and significant genes with mean count below 10.

### Round 6
- DESeq2 + Salmon: the tximport gene lengths are used as normalisation offsets (as DESeqDataSetFromTximport), tick box in the test section (default on). A comparison with the Tau22 report showed identical counts and baseMeans proportional only with the offsets.
- Volcano/MA slots of F-tests and stale slots after a new run no longer raise errors.

### Round 7
- Salmon/GENCODE: genes that share a symbol (e.g. Snord3b1, 299 symbols in M39) are no longer summed; the Ensembl id is appended.
- Volcano colours follow the calls of the analysis (omnibus gating); DESeq2 tables show the native columns (baseMean, log2FoldChange, lfcSE, pvalue, padj); the omnibus table is not listed again when the post-hoc calls are gated; the test dropdown sits under the fold change.

### Round 8
- Result tables (Salmon + GENCODE) carry gene_id (with version) and symbol columns like the Tau22 tables; plots label genes with the symbol only.
- Gene plots (renamed from Protein plots) show the groups in the order of the Sample info tab.

### Round 9
- Proteomics wording removed: files `gene_plots.R`, `gene_picker.R`, `volcano_plot_fn.R`, `gprofiler_helpers.R`, demo file `data/demo_counts.csv`; functions `gene_plot_grid`, `gene_picker_*`, `make_volcano_plot`, `heat_map_build`; the internal result column `Protein` is now `Gene`.
- Sample info table: small up/down arrows beside every column name sort the table (a click on the name still renames).
- Contrasts dropdowns follow the group order of the Sample info tab (the design and the results are unchanged).
- Omnibus option reworded: it adds its own table of genes that change in any group; the contrasts are only limited when the gate is ticked.
- GSEA: several methods (fgsea, clusterProfiler GSEA) in one common result table; a bar with filters (padj, pval, direction, |NES|, set size, leading edge, name, top N) and redundancy removal (Jaccard of the leading edge, rrvgo, simplify rule) valid for every plot and method; NES plot with up/down/both and a choice of axis and colour metric; grouped dot plot (x and panels by contrast, ontology, direction, group 1 / group 2); Manhattan plot; running-score plot.

### Round 10
- Sample info: the sort arrows go back to the original row order when the active arrow is clicked again (hidden row-index column).
- Salmon QC: the QC files are also found when they are not at the standard place below the sample folder, NaN / inf values in meta_info.json no longer break the parsing, the mapping rate falls back to mapped / processed reads, and a warning says for how many samples meta_info.json could be read. QC plots keep their legend when a group has no colour.
- Omnibus test: one line above the contrast table (genes significant in at least one comparison, not significant, download); shown also when the post-hoc calls are limited to these genes; no longer repeated per contrast.
- GSEA: clusterProfiler GSEA uses permutation p-values (fixes the `match.arg(method ...)` error); the Monte Carlo wording is removed.

### Round 11
- Sample info can be built in the app: without an uploaded file the table starts with the expression column names; *Add column*, a column selector with move left / right and remove. An uploaded sample info file replaces the table.
- Salmon QC: the QC table, mapping-rate and fragment-length plots use the sample names of the sample sheet (they were matched against the long folder names before, which gave an empty table, a lone 50 % line and NA groups).
- Legends of the QC / PCA plots follow the group order of the Sample info tab (the group vector is a factor); manual colour scales are skipped when a group has no colour (no more "No shared levels" warning).
- Omnibus test runs over all groups (helper contrasts, removed from the results again), so it also works with a single user contrast; it is skipped only with two groups.

### Round 12
- GSEA plots: the x axis (and colours / sizes where it applies) can be the count of intersecting genes (default), NES, -log10 q-value (adjusted p), -log10 p-value, ES or the gene-set size; the enrichment plot has a bars / dots style; the grouped dot plot is called "Comparison plot".
- Result files: columns with the number of terms after the filters and after the redundancy removal.
- Manhattan plot: dot size by a chosen measure (count of intersecting genes by default) instead of the direction symbol.
- Filter labels say "smaller than" / "bigger than"; "Leading edge" is "Intersecting genes".
- New: ridgeline plot of the leading-edge genes, two-group comparison (mirrored dot plot, as enrichplot::dotplot2), gene labels in the running-score plot; the panel titles of the running score sit on top and fit.
- Manhattan plot: optional shape for the direction (Activated / Suppressed).
