# ==========================================================
# Sample outlier detection for RNA-seq (replaces the pmartR rMd filter)
# VST -> PCA on the top-N most variable genes -> robust (MCD) Mahalanobis distance on the first k PCs
# -> chi-square cutoff. The cutoff is applied in pca_outliers_flag(), so changing alpha does not recompute.
# ==========================================================

# variance-stabilised values from counts (DESeq2::vst); falls back to log2(CPM + 1) when DESeq2 is missing or fails
vst_or_logcpm <- function(counts) {
  cnt <- round(as.matrix(counts)); cnt <- cnt[rowSums(cnt) > 0, , drop = FALSE]
  if (requireNamespace("DESeq2", quietly = TRUE)) {
    v <- tryCatch({
      dds <- DESeq2::DESeqDataSetFromMatrix(cnt, data.frame(dummy = rep(1, ncol(cnt)), row.names = colnames(cnt)), design = ~ 1)
      vs <- if (nrow(cnt) >= 1000) DESeq2::vst(dds, blind = TRUE) else DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)
      SummarizedExperiment::assay(vs)
    }, error = function(e) NULL)
    if (!is.null(v)) return(list(m = v, method = "VST"))
  }
  lib <- colSums(cnt); lib[lib == 0] <- 1
  list(m = log2(t(t(cnt) / lib) * 1e6 + 1), method = "log2(CPM + 1)")
}

# x: raw counts (input = "counts") or an already log-scale matrix (input = "log")
pca_outliers <- function(x, top_n = 500, k = 3, input = c("counts", "log")) {
  input <- match.arg(input)
  tr <- if (input == "counts") vst_or_logcpm(x) else list(m = as.matrix(x), method = "supplied log values")
  m <- tr$m
  n <- ncol(m)
  if (n < 6) stop("At least 6 samples are needed for the robust outlier test (found ", n, ").")
  k_eff <- max(2L, min(as.integer(k), floor(n / 3), n - 1L))
  rv <- matrixStats::rowVars(m)
  ok <- which(is.finite(rv) & rv > 0)
  if (length(ok) < 3) stop("Too few variable genes for a PCA.")
  sel <- ok[order(rv[ok], decreasing = TRUE)][seq_len(min(as.numeric(top_n), length(ok)))]
  pca <- stats::prcomp(t(m[sel, , drop = FALSE]))
  scores <- pca$x[, seq_len(k_eff), drop = FALSE]
  mcd <- rrcov::CovMcd(scores)
  rmd <- sqrt(stats::mahalanobis(scores, center = mcd@center, cov = mcd@cov))
  names(rmd) <- rownames(scores)
  list(rmd = rmd, scores = pca$x[, seq_len(min(5, ncol(pca$x))), drop = FALSE], k = k_eff, k_requested = k,
       var_expl = 100 * pca$sdev^2 / sum(pca$sdev^2), top_n = length(sel), method = tr$method,
       key = paste(dim(m), round(sum(m), 3), top_n, k))
}

pca_outliers_cutoff <- function(res, alpha = 0.025) sqrt(stats::qchisq(1 - alpha, df = res$k))
pca_outliers_flag <- function(res, alpha = 0.025) names(res$rmd)[res$rmd > pca_outliers_cutoff(res, alpha)]

pca_outliers_table <- function(res, alpha = 0.025) {
  fl <- pca_outliers_flag(res, alpha)
  d <- data.frame(Sample = fl, RMD = unname(res$rmd[fl]), Cutoff = pca_outliers_cutoff(res, alpha), stringsAsFactors = FALSE)
  d[order(-d$RMD), , drop = FALSE]
}

# robust distance per sample, with the chi-square cutoff
pca_outliers_plot <- function(res, alpha = 0.025, groups = NULL, colors = NULL) {
  d <- data.frame(Sample = names(res$rmd), RMD = unname(res$rmd), stringsAsFactors = FALSE)
  d$Group <- if (is.null(groups)) "all" else unname(groups[d$Sample])
  d$flag <- d$RMD > pca_outliers_cutoff(res, alpha)
  d <- d[order(d$RMD), ]; d$Sample <- factor(d$Sample, levels = d$Sample)
  p <- ggplot2::ggplot(d, ggplot2::aes(Sample, RMD, colour = Group, shape = flag)) +
    ggplot2::geom_hline(yintercept = pca_outliers_cutoff(res, alpha), linetype = "dashed", colour = "red") +
    ggplot2::geom_point(size = 3) +
    ggrepel::geom_text_repel(data = d[d$flag, , drop = FALSE], ggplot2::aes(label = Sample), show.legend = FALSE, size = 3.5) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), guide = "none") +
    ggplot2::labs(x = NULL, y = sprintf("Robust Mahalanobis distance (%d PCs, top %d genes)", res$k, res$top_n),
                  subtitle = sprintf("Dashed line: chi-square cutoff at p = %g | %s", 1 - alpha, res$method)) +
    ggplot2::theme_bw() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1))
  if (!is.null(colors) && all(unique(as.character(d$Group)) %in% names(colors))) p <- p + ggplot2::scale_colour_manual(values = colors, name = "Group")
  p
}

# PC1 vs PC2 with the flagged samples marked
pca_outliers_scores_plot <- function(res, alpha = 0.025, groups = NULL, colors = NULL) {
  d <- data.frame(Sample = rownames(res$scores), PC1 = res$scores[, 1], PC2 = res$scores[, 2], stringsAsFactors = FALSE)
  d$Group <- if (is.null(groups)) "all" else unname(groups[d$Sample])
  d$flag <- d$Sample %in% pca_outliers_flag(res, alpha)
  p <- ggplot2::ggplot(d, ggplot2::aes(PC1, PC2, colour = Group)) +
    ggplot2::geom_point(ggplot2::aes(shape = flag), size = 3) +
    ggplot2::geom_point(data = d[d$flag, , drop = FALSE], shape = 4, size = 6, colour = "black", stroke = 1.2) +
    ggrepel::geom_text_repel(ggplot2::aes(label = Sample), size = 3, show.legend = FALSE) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), guide = "none") +
    ggplot2::labs(x = sprintf("PC1 (%.0f%%)", res$var_expl[1]), y = sprintf("PC2 (%.0f%%)", res$var_expl[2])) +
    ggplot2::theme_bw()
  if (!is.null(colors) && all(unique(as.character(d$Group)) %in% names(colors))) p <- p + ggplot2::scale_colour_manual(values = colors, name = "Group")
  p
}
