# ==========================================================
# Low-count filtering and normalisation for RNA-seq counts (Phase 2)
# Count filtering and normalisation (DESeq2-style filter, TMM / RLE / median-of-ratios).
# ==========================================================

# Genes worth testing: edgeR::filterByExpr when edgeR is installed, otherwise the same rule written out.
# counts: genes x samples; group: vector with one entry per sample (the Group column).
filter_low_counts <- function(counts, group, min_count = 10, min_total_count = 15, min_prop = 0.7, large_n = 10) {
  counts <- as.matrix(counts)
  group <- factor(group)
  if (length(group) != ncol(counts)) stop("group must have one entry per sample.")
  if (requireNamespace("edgeR", quietly = TRUE))
    return(as.vector(edgeR::filterByExpr(counts, group = group, min.count = min_count,
                                         min.total.count = min_total_count, large.n = large_n, min.prop = min_prop)))
  lib <- colSums(counts)
  cutoff <- min_count / (median(lib) / 1e6)
  cpm <- t(t(counts) / lib) * 1e6
  n <- min(table(group)); if (n > large_n) n <- large_n + (n - large_n) * min_prop
  (rowSums(cpm >= cutoff) >= n - 1e-8) & rowSums(counts) >= min_total_count
}

# DESeq2 vignette recipe: a gene is kept when it has at least min_count reads in as many samples as the smallest group
filter_min_group <- function(counts, group, min_count = 10) {
  counts <- as.matrix(counts); group <- factor(group)
  if (length(group) != ncol(counts)) stop("group must have one entry per sample.")
  as.vector(rowSums(counts >= min_count) >= min(table(group)))
}

NORM_CHOICES <- c("TMM (edgeR)" = "TMM",
                  "RLE (edgeR)" = "RLE",
                  "Upper quartile (edgeR)" = "upperquartile",
                  "Median-of-ratios (DESeq2)" = "MOR",
                  "VST (DESeq2, exploration)" = "VST",
                  "rlog (DESeq2, exploration, slow)" = "rlog",
                  "None (library size only, CPM)" = "none")

NORM_NOTES <- c(
  TMM = "Scaling factors by trimmed mean of M-values; values are log2 CPM with the effective library sizes. Standard for edgeR and limma-voom.",
  RLE = "Scaling factors by relative log expression (like DESeq2's size factors, computed in edgeR); log2 CPM.",
  upperquartile = "Scaling factors from the upper quartile of the counts; log2 CPM.",
  MOR = "DESeq2 size factors (median-of-ratios); values are log2(normalised count + 1).",
  VST = "DESeq2 variance-stabilising transformation (blind). For PCA, heatmaps and SVA - differential expression always starts from the counts.",
  rlog = "DESeq2 regularised log (blind). Slow above ~30 samples. For PCA, heatmaps and SVA - differential expression always starts from the counts.",
  none = "Only the library size is corrected (log2 CPM).")

# returns list(values = genes x samples matrix on a log2 scale, factors, lib, method, scale, note)
# The counts themselves are never changed: differential expression engines use the (filtered) counts plus these factors.
norm_counts <- function(counts, method = c("TMM", "RLE", "upperquartile", "MOR", "VST", "rlog", "none")) {
  method <- match.arg(method)
  counts <- as.matrix(counts); counts <- counts[rowSums(counts) > 0, , drop = FALSE]
  if (nrow(counts) < 10) stop("Fewer than 10 genes with counts: relax the filter.")
  lib <- colSums(counts)
  if (method %in% c("TMM", "RLE", "upperquartile", "none")) {
    if (!requireNamespace("edgeR", quietly = TRUE)) stop("The 'edgeR' package is not installed.")
    y <- edgeR::DGEList(counts)
    if (method != "none") y <- edgeR::calcNormFactors(y, method = method)
    fac <- y$samples$norm.factors
    return(list(values = edgeR::cpm(y, log = TRUE, prior.count = 2), factors = setNames(fac, colnames(counts)), lib = lib,
                method = method, scale = "log2 CPM", note = NORM_NOTES[[method]]))
  }
  if (!requireNamespace("DESeq2", quietly = TRUE)) stop("The 'DESeq2' package is not installed.")
  cnt <- round(counts)
  if (method == "MOR") {
    sf <- tryCatch(DESeq2::estimateSizeFactorsForMatrix(cnt), error = function(e)
      stop("Median-of-ratios failed (every gene has at least one zero): filter the genes more strictly or use TMM."))
    return(list(values = log2(t(t(cnt) / sf) + 1), factors = sf, lib = lib, method = method,
                scale = "log2(normalised count + 1)", note = NORM_NOTES[[method]]))
  }
  dds <- DESeq2::DESeqDataSetFromMatrix(cnt, data.frame(dummy = rep(1, ncol(cnt)), row.names = colnames(cnt)), design = ~ 1)
  tr <- if (method == "VST") { if (nrow(cnt) >= 1000) DESeq2::vst(dds, blind = TRUE) else DESeq2::varianceStabilizingTransformation(dds, blind = TRUE) }
        else DESeq2::rlog(dds, blind = TRUE)
  list(values = SummarizedExperiment::assay(tr), factors = setNames(rep(NA_real_, ncol(cnt)), colnames(cnt)), lib = lib,
       method = method, scale = if (method == "VST") "VST (log2 scale)" else "rlog (log2 scale)", note = NORM_NOTES[[method]])
}

.nm_long <- function(m, groups, max_genes = 3000, center = FALSE) {
  if (nrow(m) > max_genes) m <- m[round(seq(1, nrow(m), length.out = max_genes)), , drop = FALSE]
  if (center) m <- m - matrixStats::rowMedians(m)
  d <- data.frame(Sample = factor(rep(colnames(m), each = nrow(m)), levels = colnames(m)), v = as.vector(m))
  d$Group <- if (is.null(groups)) "all" else unname(groups[as.character(d$Sample)])
  d
}
.nm_fill <- function(p, colors, kind = c("fill", "colour")) {
  kind <- match.arg(kind)
  if (is.null(colors)) return(p)
  if (!all(unique(as.character(p$data$Group)) %in% names(colors))) return(p)       # no colour for some group: default palette
  if (kind == "fill") p + ggplot2::scale_fill_manual(values = colors, name = "Group") else p + ggplot2::scale_colour_manual(values = colors, name = "Group")
}

# relative log expression: each value minus the gene median; well-normalised samples are centred on 0 with similar spread
plot_rle <- function(values, groups = NULL, colors = NULL, title = "") {
  d <- .nm_long(values, groups, center = TRUE)
  .nm_fill(ggplot2::ggplot(d, ggplot2::aes(Sample, v, fill = Group)) +
             ggplot2::geom_boxplot(outlier.size = 0.3, linewidth = 0.3) + ggplot2::geom_hline(yintercept = 0, colour = "red", linetype = "dashed") +
             ggplot2::labs(x = NULL, y = "Relative log expression", title = title) + ggplot2::theme_bw() +
             ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1)), colors)
}

plot_norm_density <- function(values, groups = NULL, colors = NULL, title = "", xlab = "log2 expression") {
  d <- .nm_long(values, groups)
  .nm_fill(ggplot2::ggplot(d, ggplot2::aes(v, group = Sample, colour = Group)) + ggplot2::geom_density(linewidth = 0.5, key_glyph = "path") +
             ggplot2::labs(x = xlab, y = "Density", title = title) + ggplot2::theme_bw(), colors, "colour")
}

# average log2 CPM of every gene, genes removed by the filter in red
plot_filter_density <- function(counts, keep) {
  lib <- colSums(counts); lib[lib == 0] <- 1
  avg <- rowMeans(log2(t(t(counts) / lib) * 1e6 + 0.5))
  d <- data.frame(avg = avg, Gene = ifelse(keep, "kept", "removed"))
  ggplot2::ggplot(d, ggplot2::aes(avg, fill = Gene, colour = Gene)) + ggplot2::geom_density(alpha = 0.3) +
    ggplot2::scale_fill_manual(values = c(kept = "#2c7fb8", removed = "#d95f0e")) +
    ggplot2::scale_colour_manual(values = c(kept = "#2c7fb8", removed = "#d95f0e")) +
    ggplot2::labs(x = "Average log2 CPM per gene", y = "Density") + ggplot2::theme_bw()
}
