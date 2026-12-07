# ==========================================================
# Count-level QC plots (Phase 1). `groups` is a named vector sample -> Group, `colors` a named vector Group -> colour.
# ==========================================================
.qc_df <- function(samples, groups, colors) {
  d <- data.frame(Sample = samples, stringsAsFactors = FALSE)
  d$Group <- if (is.null(groups)) "all" else unname(groups[samples])
  d$Sample <- factor(d$Sample, levels = samples)
  d
}
.qc_fill <- function(p, colors, aes = c("fill", "colour")) {
  aes <- match.arg(aes)
  if (is.null(colors)) return(p)
  lv <- unique(as.character(p$data$Group)); if (!all(lv %in% names(colors))) return(p)    # groups without a colour: default palette (keeps the legend)
  if (aes == "fill") p + ggplot2::scale_fill_manual(values = colors, name = "Group")
  else p + ggplot2::scale_colour_manual(values = colors, name = "Group")
}
.qc_theme <- function() ggplot2::theme_bw() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1))

qc_lib_size <- function(counts, groups = NULL, colors = NULL) {
  d <- .qc_df(colnames(counts), groups, colors); d$Millions <- colSums(counts) / 1e6
  .qc_fill(ggplot2::ggplot(d, ggplot2::aes(Sample, Millions, fill = Group)) + ggplot2::geom_col() +
             ggplot2::labs(x = NULL, y = "Library size (million counts)") + .qc_theme(), colors)
}

qc_detected_genes <- function(counts, groups = NULL, colors = NULL, min_count = 1) {
  d <- .qc_df(colnames(counts), groups, colors); d$Genes <- colSums(counts >= min_count)
  .qc_fill(ggplot2::ggplot(d, ggplot2::aes(Sample, Genes, fill = Group)) + ggplot2::geom_col() +
             ggplot2::labs(x = NULL, y = sprintf("Genes with count >= %g", min_count)) + .qc_theme(), colors)
}

# density of log2(CPM + 1) per sample (genes with all-zero counts removed)
qc_count_density <- function(counts, groups = NULL, colors = NULL) {
  counts <- counts[rowSums(counts) > 0, , drop = FALSE]
  lc <- log2(t(t(counts) / pmax(colSums(counts), 1)) * 1e6 + 1)
  long <- data.frame(Sample = rep(colnames(lc), each = nrow(lc)), v = as.vector(lc), stringsAsFactors = FALSE)
  long$Group <- if (is.null(groups)) "all" else unname(groups[long$Sample])
  .qc_fill(ggplot2::ggplot(long, ggplot2::aes(v, group = Sample, colour = Group)) + ggplot2::geom_density(linewidth = 0.5, key_glyph = "path") +
             ggplot2::labs(x = "log2(CPM + 1)", y = "Density") + ggplot2::theme_bw(), colors, "colour")
}

# sample-sample Spearman correlation of a log-scale matrix
qc_sample_cor <- function(logm, groups = NULL) {
  cm <- stats::cor(logm, method = "spearman", use = "pairwise.complete.obs")
  ord <- if (ncol(cm) > 2) stats::hclust(stats::as.dist(1 - cm))$order else seq_len(ncol(cm))
  lv <- colnames(cm)[ord]
  d <- expand.grid(A = lv, B = lv, stringsAsFactors = FALSE)
  d$r <- as.vector(cm[lv, lv]); d$A <- factor(d$A, levels = lv); d$B <- factor(d$B, levels = rev(lv))
  ggplot2::ggplot(d, ggplot2::aes(A, B, fill = r)) + ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient(low = "#fee8c8", high = "#b30000", name = "Spearman") +
    ggplot2::labs(x = NULL, y = NULL) + .qc_theme()
}

# mean-variance relationship of the raw counts (log scale) with the Poisson line (variance = mean)
qc_mean_var <- function(counts) {
  counts <- counts[rowSums(counts) > 0, , drop = FALSE]
  d <- data.frame(mean = rowMeans(counts), var = matrixStats::rowVars(counts))
  d <- d[d$mean > 0 & d$var > 0, , drop = FALSE]
  ggplot2::ggplot(d, ggplot2::aes(mean, var)) + ggplot2::geom_point(alpha = 0.25, size = 0.8) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "red", linetype = "dashed") +
    ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
    ggplot2::labs(x = "Mean count", y = "Variance", subtitle = "Dashed: Poisson (variance = mean); points above it show over-dispersion") +
    ggplot2::theme_bw()
}

qc_salmon_mapping <- function(qc, groups = NULL, colors = NULL) {
  d <- .qc_df(qc$Sample, groups, colors); d$Rate <- qc$MappingRate
  .qc_fill(ggplot2::ggplot(d, ggplot2::aes(Sample, Rate, fill = Group)) + ggplot2::geom_col() +
             ggplot2::geom_hline(yintercept = 50, linetype = "dashed", colour = "red") +
             ggplot2::labs(x = NULL, y = "Salmon mapping rate (%)") + .qc_theme(), colors)
}

qc_salmon_fld <- function(qc, groups = NULL, colors = NULL, keep = NULL) {
  fld <- attr(qc, "fld")
  if (!is.null(keep)) fld <- fld[names(fld) %in% keep]
  if (!length(fld)) return(NULL)
  long <- do.call(rbind, lapply(names(fld), function(s)
    data.frame(Sample = s, len = seq_along(fld[[s]]) - 1, p = fld[[s]], stringsAsFactors = FALSE)))
  long <- long[long$len <= 600, ]
  long$Group <- if (is.null(groups)) "all" else unname(groups[long$Sample])
  .qc_fill(ggplot2::ggplot(long, ggplot2::aes(len, p, group = Sample, colour = Group)) + ggplot2::geom_line(linewidth = 0.5) +
             ggplot2::labs(x = "Fragment length (bp)", y = "Fraction of fragments") + ggplot2::theme_bw(), colors, "colour")
}

# ---------- QC columns of the sample sheet (read counts / percentages from the trimming and mapping steps) ----------
# numeric columns that look like a percentage or a read count of a pipeline step (names are matched case-insensitively)
qc_sheet_cols <- function(meta) {
  num <- names(meta)[vapply(meta, is.numeric, logical(1))]
  pct <- grep("^pct_|_pct$|percent", num, ignore.case = TRUE, value = TRUE)
  stages <- c(raw = "raw.*(read|frag)", trimmed = "trim.*(read|frag)", clean = "clean.*(read|frag)", mapped = "^mapped.*(frag|read)|^mapped_")
  funnel <- Filter(Negate(is.na), vapply(stages, function(rx) { m <- setdiff(grep(rx, num, ignore.case = TRUE, value = TRUE), pct)
                                                              if (length(m)) m[1] else NA_character_ }, ""))
  list(pct = pct, funnel = funnel)
}

# samples beyond median -/+ k MAD (high is bad for rRNA, low is bad for the other percentages)
qc_sheet_flags <- function(meta, cols, k = 3) {
  out <- lapply(cols, function(cn) {
    x <- meta[[cn]]; md <- stats::median(x, na.rm = TRUE); s <- stats::mad(x, na.rm = TRUE)
    if (!is.finite(s) || s == 0) return(NULL)
    high <- grepl("rrna|contamin", cn, ignore.case = TRUE)
    bad <- if (high) x > md + k * s else x < md - k * s
    bad[is.na(bad)] <- FALSE
    if (!any(bad)) NULL else data.frame(Sample = rownames(meta)[bad], Column = cn, Value = x[bad], Median = md, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  if (is.null(out)) data.frame(Sample = character(0), Column = character(0), Value = numeric(0), Median = numeric(0)) else out
}

qc_sheet_pct <- function(meta, cols, groups = NULL, colors = NULL, k = 3) {
  d <- do.call(rbind, lapply(cols, function(cn) {
    x <- .qc_df(rownames(meta), groups, colors); x$Value <- meta[[cn]]; x$Column <- cn; x }))
  lim <- do.call(rbind, lapply(cols, function(cn) {
    x <- meta[[cn]]; md <- stats::median(x, na.rm = TRUE); s <- stats::mad(x, na.rm = TRUE)
    if (!is.finite(s) || s == 0) NULL
    else data.frame(Column = cn, y = md + (if (grepl("rrna|contamin", cn, ignore.case = TRUE)) 1 else -1) * k * s) }))
  p <- ggplot2::ggplot(d, ggplot2::aes(Sample, Value, fill = Group)) + ggplot2::geom_col() +
    ggplot2::facet_wrap(~Column, scales = "free_y") + ggplot2::labs(x = NULL, y = NULL) + .qc_theme()
  if (!is.null(lim)) p <- p + ggplot2::geom_hline(data = lim, ggplot2::aes(yintercept = y), linetype = "dashed", colour = "red")
  .qc_fill(p, colors)
}

# read funnel: how many reads are left after every step
qc_sheet_funnel <- function(meta, cols, groups = NULL, colors = NULL) {
  d <- do.call(rbind, lapply(names(cols), function(st) {
    x <- .qc_df(rownames(meta), groups, colors); x$Reads <- meta[[cols[[st]]]] / 1e6; x$Step <- factor(st, levels = names(cols)); x }))
  ggplot2::ggplot(d, ggplot2::aes(Sample, Reads, fill = Step)) + ggplot2::geom_col(position = "dodge") +
    ggplot2::labs(x = NULL, y = "Millions (read pairs / fragments)") + .qc_theme()
}

# depth recorded by the pipeline against the library size of the count table (a sample far off the line deserves a look)
qc_sheet_depth <- function(meta, col, counts, groups = NULL, colors = NULL) {
  d <- .qc_df(colnames(counts), groups, colors)
  d$Depth <- meta[colnames(counts), col] / 1e6; d$Lib <- colSums(counts) / 1e6
  p <- ggplot2::ggplot(d, ggplot2::aes(Depth, Lib, colour = Group)) + ggplot2::geom_point(size = 2) +
    ggrepel::geom_text_repel(ggplot2::aes(label = Sample), size = 2.8, show.legend = FALSE, max.overlaps = Inf) +
    ggplot2::labs(x = paste(col, "(millions)"), y = "Counted reads in the table (millions)") + ggplot2::theme_bw()
  .qc_fill(p, colors, "colour")
}
