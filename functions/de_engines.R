# ==========================================================
# Differential expression engines (Phase 5): limma-voom / limma-trend (de_functions.R), edgeR quasi-likelihood, DESeq2 (Wald)
# Every engine returns the SAME result list as run_limma_pipeline():
#   tops (per contrast: Protein, logFC, AveExpr, t, P.Value, adj.P.Val), dt (genes x contrasts, -1/0/1), p_value, fsets,
#   single_names, ftest_names, design, contrast_matrix, test, engine, correlation, weights, rank_stats (named t per contrast)
# Engine specific extras: disp (dispersion info for the plot), fit/cfit (limma only).
# ==========================================================
DE_ENGINES <- c("limma-voom" = "voom", "edgeR quasi-likelihood" = "edger", "DESeq2 (Wald; LRT for F-tests)" = "deseq2")

# signed z score from a p value (used where an engine reports no t statistic)
.z_from_p <- function(p, sgn) sgn * stats::qnorm(pmin(pmax(p, 1e-300), 1) / 2, lower.tail = FALSE)

# one tidy data frame per contrast from the engine specific columns
.top_df <- function(genes, logFC, AveExpr, t, P.Value, adj.P.Val) {
  d <- data.frame(Protein = genes, logFC = logFC, AveExpr = AveExpr, t = t, P.Value = P.Value, adj.P.Val = adj.P.Val,
                  stringsAsFactors = FALSE)
  rownames(d) <- genes
  d
}

# Up / Down calls, F-test blocks and the result list shared by edgeR and DESeq2.
# tops_single: named list (contrast -> .top_df); lfc_dt: log2 fold-change threshold applied on top of the FDR (0 = none);
# ftests: named list (F-test name -> data.frame(F, P.Value, adj.P.Val), rows in the order of genes)
.finalize_engine <- function(tops_single, cm, p.value, lfc_dt = 0, ftests = NULL) {
  genes <- rownames(tops_single[[1]])
  fsets <- attr(cm, "fsets"); order_names <- attr(cm, "order_names")
  if (is.null(order_names)) order_names <- colnames(cm)
  calls1 <- vapply(names(tops_single), function(cn) {
    tt <- tops_single[[cn]][genes, , drop = FALSE]
    sig <- !is.na(tt$adj.P.Val) & tt$adj.P.Val < p.value & (lfc_dt <= 0 | abs(tt$logFC) > lfc_dt)
    as.integer(sig) * as.integer(sign(tt$logFC))
  }, integer(length(genes)))
  calls1 <- matrix(calls1, nrow = length(genes), dimnames = list(genes, names(tops_single)))
  dt <- matrix(0L, length(genes), length(order_names), dimnames = list(genes, order_names))
  tops <- list()
  for (nm in order_names) {
    if (nm %in% names(fsets)) {
      cols <- fsets[[nm]]; ft <- ftests[[nm]]
      lf <- vapply(cols, function(cn) tops_single[[cn]][genes, "logFC"], numeric(length(genes)))
      lf <- matrix(lf, nrow = length(genes), dimnames = list(genes, cols))
      cl <- as.data.frame(calls1[, cols, drop = FALSE]); colnames(cl) <- paste0(cols, "_call")
      tt <- cbind(data.frame(Protein = genes, F = ft$F, P.Value = ft$P.Value, adj.P.Val = ft$adj.P.Val, check.names = FALSE),
                  as.data.frame(lf), data.frame(AveExpr = tops_single[[cols[1]]][genes, "AveExpr"]), cl)
      rownames(tt) <- genes
      any_call <- rowSums(calls1[, cols, drop = FALSE] != 0) > 0
      dt[, nm] <- as.integer(!is.na(tt$adj.P.Val) & tt$adj.P.Val < p.value & any_call)
      tops[[nm]] <- tt
    } else {
      dt[, nm] <- calls1[, nm]
      tt <- tops_single[[nm]]; tops[[nm]] <- tt[order(tt$P.Value), , drop = FALSE]
    }
  }
  single <- setdiff(order_names, names(fsets))
  list(dt = dt, tops = tops, p_value = p.value, fsets = fsets, single_names = single, ftest_names = names(fsets),
       rank_stats = lapply(tops_single[single], function(tt) stats::setNames(tt$t, tt$Protein)))
}

# ---------------- edgeR quasi-likelihood ----------------
run_edger_pipeline <- function(counts, design, contrast_matrix, norm_factors = NULL, test = c("eBayes", "treat"),
                               fc = 1.2, lfc = 0, robust = TRUE, adjust.method = "BH", p.value = 0.05,
                               progress = function(m) NULL) {
  test <- match.arg(test)
  if (!requireNamespace("edgeR", quietly = TRUE)) stop("The 'edgeR' package is not installed.")
  counts <- as.matrix(counts)[, rownames(design), drop = FALSE]
  counts <- counts[rowSums(counts) > 0, , drop = FALSE]
  y <- edgeR::DGEList(counts)
  if (is.null(norm_factors)) y <- edgeR::calcNormFactors(y, method = "TMM")
  else y$samples$norm.factors <- as.numeric(norm_factors[colnames(counts)])
  progress("estimateDisp"); y <- edgeR::estimateDisp(y, design, robust = robust)
  progress("glmQLFit"); fit <- edgeR::glmQLFit(y, design, robust = robust)
  cm <- contrast_matrix; fsets <- attr(cm, "fsets")
  tops_single <- list()
  progress(if (test == "treat") "glmTreat" else "glmQLFTest")
  for (cn in colnames(cm)) {
    res <- if (test == "treat") edgeR::glmTreat(fit, contrast = cm[, cn], lfc = log2(fc))
           else edgeR::glmQLFTest(fit, contrast = cm[, cn])
    tt <- edgeR::topTags(res, n = Inf, adjust.method = adjust.method, sort.by = "none")$table
    tstat <- if (test == "treat") .z_from_p(tt$PValue, sign(tt$logFC)) else sign(tt$logFC) * sqrt(pmax(tt$F, 0))
    tops_single[[cn]] <- .top_df(rownames(tt), tt$logFC, tt$logCPM, tstat, tt$PValue, tt$FDR)
  }
  ftests <- NULL
  if (length(fsets)) {
    progress("F-tests")
    ftests <- lapply(fsets, function(cols) {
      r <- edgeR::glmQLFTest(fit, contrast = cm[, cols, drop = FALSE])
      tt <- edgeR::topTags(r, n = Inf, adjust.method = adjust.method, sort.by = "none")$table
      data.frame(F = tt$F, P.Value = tt$PValue, adj.P.Val = tt$FDR)[match(rownames(tops_single[[1]]), rownames(tt)), ]
    })
  }
  out <- .finalize_engine(tops_single, cm, p.value, lfc_dt = if (test == "treat") 0 else lfc, ftests = ftests)
  c(out, list(fit = NULL, cfit = NULL, design = design, contrast_matrix = cm, test = test, engine = "edgeR quasi-likelihood",
              correlation = NULL, weights = NULL,
              disp = list(kind = "edger", mean = y$AveLogCPM, tagwise = y$tagwise.dispersion, trended = y$trended.dispersion,
                          common = y$common.dispersion)))
}

# ---------------- DESeq2 (Wald for single contrasts, likelihood-ratio test for joint F-tests; same model matrix as the other engines) ----------------
run_deseq2_pipeline <- function(counts, design, contrast_matrix, test = c("eBayes", "treat"), fc = 1.2, lfc = 0,
                                shrink = c("none", "ashr", "normal"), adjust.method = "BH", p.value = 0.05,
                                progress = function(m) NULL, avg_len = NULL) {
  test <- match.arg(test); shrink <- match.arg(shrink)
  if (!requireNamespace("DESeq2", quietly = TRUE)) stop("The 'DESeq2' package is not installed.")
  cm <- contrast_matrix; fsets <- attr(cm, "fsets")
  cnt <- round(as.matrix(counts)[, rownames(design), drop = FALSE]); cnt <- cnt[rowSums(cnt) > 0, , drop = FALSE]
  storage.mode(cnt) <- "integer"                                  # (silences 'converting counts to integer mode')
  dds <- DESeq2::DESeqDataSetFromMatrix(cnt, data.frame(dummy = rep(1, ncol(cnt)), row.names = colnames(cnt)), design = ~ 1)
  if (!is.null(avg_len)) {                                        # tximport gene lengths: the offsets of DESeqDataSetFromTximport
    al <- as.matrix(avg_len)[rownames(cnt), colnames(cnt), drop = FALSE]
    if (anyNA(al) || any(al <= 0)) stop("The gene-length matrix has missing or zero values: untick the length offsets.")
    SummarizedExperiment::assays(dds)[["avgTxLength"]] <- al
  }
  progress("DESeq")
  dds <- tryCatch(DESeq2::DESeq(dds, full = design, betaPrior = FALSE, quiet = TRUE),
                  error = function(e) DESeq2::DESeq(dds, full = design, betaPrior = FALSE, quiet = TRUE, sfType = "poscounts"))
  warn <- character(0)
  tops_single <- list(); n_untested <- integer(0); native <- list()
  progress("results")
  for (cn in colnames(cm)) {
    res <- DESeq2::results(dds, contrast = as.numeric(cm[, cn]), lfcThreshold = if (test == "treat") log2(fc) else 0,
                           altHypothesis = "greaterAbs", alpha = p.value, pAdjustMethod = adjust.method)
    lf <- res$log2FoldChange
    if (shrink != "none") {
      sh <- tryCatch(DESeq2::lfcShrink(dds, contrast = as.numeric(cm[, cn]), res = res, type = shrink, quiet = TRUE), error = function(e) e)
      if (inherits(sh, "error")) warn <- c(warn, paste0("Shrinkage '", shrink, "' failed for ", cn, ": ", conditionMessage(sh)))
      else lf <- sh$log2FoldChange
    }
    native[[cn]] <- data.frame(Protein = rownames(res), baseMean = res$baseMean, log2FoldChange = lf, lfcSE = res$lfcSE,
                               pvalue = res$pvalue, padj = res$padj, stringsAsFactors = FALSE)   # the exact DESeq2 output
    n_untested[cn] <- sum(is.na(res$padj))                                 # outlier genes / independent filtering
    p <- res$pvalue; q <- res$padj; p[is.na(p)] <- 1; q[is.na(q)] <- 1       # genes DESeq2 could not test count as not significant
    st <- res$stat; st[is.na(st)] <- 0
    tops_single[[cn]] <- .top_df(rownames(res), lf, log2(res$baseMean + 1), st, p, q)
  }
  # joint F-tests: likelihood-ratio test of the full model against the model with the tested contrasts set to zero
  # (reduced model matrix = full matrix times a basis of {b : C'b = 0}); uses the dispersions of the full model, no second DESeq() run
  ftests <- NULL
  if (length(fsets)) {
    progress("likelihood-ratio tests")
    ftests <- lapply(fsets, function(cols) {
      C <- as.matrix(cm[, cols, drop = FALSE]); q <- qr(C)
      Z <- qr.Q(q, complete = TRUE)[, -seq_len(q$rank), drop = FALSE]
      if (!ncol(Z)) stop("The F-test removes every coefficient of the model: add a covariate or use a smaller test.")
      red <- design %*% Z; colnames(red) <- paste0("R", seq_len(ncol(red)))
      lrt <- DESeq2::nbinomLRT(dds, full = design, reduced = red, quiet = TRUE)
      rs <- DESeq2::results(lrt, pAdjustMethod = adjust.method)
      p <- rs$pvalue; qv <- rs$padj; p[is.na(p)] <- 1; qv[is.na(qv)] <- 1
      data.frame(F = rs$stat, P.Value = p, adj.P.Val = qv)[match(rownames(tops_single[[1]]), rownames(rs)), ]
    })
  }
  mc <- S4Vectors::mcols(dds)
  out <- .finalize_engine(tops_single, cm, p.value, lfc_dt = if (test == "treat") 0 else lfc, ftests = ftests)
  c(out, list(fit = NULL, cfit = NULL, design = design, contrast_matrix = cm, test = test,
              engine = paste0("DESeq2 Wald", if (test == "treat") " (lfcThreshold)", if (!is.null(avg_len)) " + length offsets", if (length(fsets)) " + LRT (F-tests)", if (shrink != "none") paste0(" + ", shrink, " shrinkage") else ""),
              correlation = NULL, weights = NULL, warnings = warn, n_untested = n_untested, native = native,
              disp = list(kind = "deseq2", mean = mc[["baseMean"]], gene = mc[["dispGeneEst"]], fit = mc[["dispFit"]],
                          final = tryCatch(as.numeric(DESeq2::dispersions(dds)), error = function(e) mc[["dispMap"]]))))
}

# ---------------- dispatcher ----------------
# y: log-scale matrix (limma-trend / design check), counts: raw (filtered) counts for the count engines
run_de_engine <- function(engine = c("voom", "edger", "deseq2", "trend"), y, design, contrast_matrix, counts = NULL,
                          norm_factors = NULL, block = NULL, use_aw = FALSE, test = c("eBayes", "treat"), fc = 1.2,
                          trend = FALSE, robust = TRUE, lfc = 0, dt_method = "separate", adjust.method = "BH",
                          p.value = 0.05, shrink = "none", progress = function(m) NULL, avg_len = NULL) {
  engine <- match.arg(engine); test <- match.arg(test)
  if (engine %in% c("voom", "edger", "deseq2") && is.null(counts)) stop("This engine needs raw counts.")
  switch(engine,
    voom  = run_limma_pipeline(y, design, contrast_matrix, block = block, use_aw = use_aw, test = test, fc = fc, trend = trend,
                               robust = robust, lfc = lfc, dt_method = dt_method, adjust.method = adjust.method, p.value = p.value,
                               progress = progress, counts = counts, norm_factors = norm_factors),
    trend = run_limma_pipeline(y, design, contrast_matrix, block = block, use_aw = use_aw, test = test, fc = fc, trend = trend,
                               robust = robust, lfc = lfc, dt_method = dt_method, adjust.method = adjust.method, p.value = p.value,
                               progress = progress),
    edger = run_edger_pipeline(counts, design, contrast_matrix, norm_factors, test, fc, lfc, robust, adjust.method, p.value, progress),
    deseq2 = run_deseq2_pipeline(counts, design, contrast_matrix, test, fc, lfc, shrink, adjust.method, p.value, progress, avg_len = avg_len))
}

# ---------------- plots ----------------
# MA plot of one contrast: logFC against the average expression, coloured by the decision (-1 / 0 / 1)
plot_ma <- function(tt, calls, lfc = 0, title = NULL, genes = character(0), label_size = 2.5, grid_lines = FALSE) {
  if (!is.finite(lfc)) lfc <- 0
  d <- data.frame(gene = tt$Protein, A = tt$AveExpr, M = tt$logFC,
                  call = factor(calls[tt$Protein], levels = c(-1, 0, 1), labels = c("Down", "NS", "Up")), stringsAsFactors = FALSE)
  p <- ggplot2::ggplot(d, ggplot2::aes(A, M, colour = call)) + ggplot2::geom_point(size = 0.8, alpha = 0.6) +
    ggplot2::scale_colour_manual(values = c(Down = "#2c7bb6", NS = "grey70", Up = "#d7191c"), drop = FALSE, name = NULL) +
    ggplot2::geom_hline(yintercept = 0, colour = "black") +
    ggplot2::labs(x = "Average expression (log2)", y = "log2 fold change", title = title) + ggplot2::theme_bw()
  if (!isTRUE(grid_lines)) p <- p + ggplot2::theme(panel.grid = ggplot2::element_blank())
  if (lfc > 0) p <- p + ggplot2::geom_hline(yintercept = c(-lfc, lfc), linetype = "dashed", colour = "grey30")
  lab <- d[d$gene %in% genes, , drop = FALSE]
  if (nrow(lab)) {                                    # the same labelled genes as the volcano plot: boxed, colour = side
    lab$side <- ifelse(lab$M >= 0, "#d7191c", "#2c7bb6"); lab$gene <- display_name(lab$gene)
    p <- p + ggrepel::geom_label_repel(data = lab, ggplot2::aes(label = gene), colour = lab$side, fill = "white", size = label_size,
                                       linewidth = 0.25, max.overlaps = Inf, box.padding = 0.4, min.segment.length = 0, show.legend = FALSE)
  }
  p
}

# dispersion / mean-variance plot of the engine that was used (NULL when the engine stores nothing)
plot_dispersion <- function(res) {
  d <- res$disp
  if (!is.null(d) && identical(d$kind, "edger")) {
    df <- data.frame(x = d$mean, BCV = sqrt(d$tagwise), trend = sqrt(d$trended))
    return(ggplot2::ggplot(df, ggplot2::aes(x, BCV)) + ggplot2::geom_point(size = 0.6, alpha = 0.4) +
             ggplot2::geom_line(ggplot2::aes(y = trend), colour = "blue", linewidth = 0.9) +
             ggplot2::geom_hline(yintercept = sqrt(d$common), colour = "red", linetype = "dashed") +
             ggplot2::labs(x = "Average log2 CPM", y = "Biological coefficient of variation", title = "edgeR dispersion (BCV)") + ggplot2::theme_bw())
  }
  if (!is.null(d) && identical(d$kind, "deseq2")) {
    n <- length(d$mean)
    col <- function(x) if (length(x) == n) as.numeric(x) else rep(NA_real_, n)       # a column DESeq2 did not store is left out
    df <- data.frame(m = as.numeric(d$mean), gene = col(d$gene), fit = col(d$fit), final = col(d$final))
    df <- df[is.finite(df$m) & df$m > 0, , drop = FALSE]
    p <- ggplot2::ggplot(df, ggplot2::aes(m))
    if (any(is.finite(df$gene))) p <- p + ggplot2::geom_point(ggplot2::aes(y = gene), size = 0.6, alpha = 0.4, colour = "grey40", na.rm = TRUE)
    if (any(is.finite(df$final))) p <- p + ggplot2::geom_point(ggplot2::aes(y = final), size = 0.5, alpha = 0.4, colour = "#2c7bb6", na.rm = TRUE)
    if (any(is.finite(df$fit))) p <- p + ggplot2::geom_line(ggplot2::aes(y = fit), colour = "red", linewidth = 0.9, na.rm = TRUE)
    return(p + ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
             ggplot2::labs(x = "Mean of normalised counts", y = "Dispersion",
                           title = "DESeq2 dispersion (grey: gene-wise, blue: final, red: fit)") + ggplot2::theme_bw())
  }
  if (!is.null(res$voom_xy)) {
    df <- data.frame(x = res$voom_xy$x, y = res$voom_xy$y)
    p <- ggplot2::ggplot(df, ggplot2::aes(x, y)) + ggplot2::geom_point(size = 0.5, alpha = 0.3) +
      ggplot2::labs(x = "log2(count size + 0.5)", y = "sqrt(standard deviation)", title = "voom mean-variance trend") + ggplot2::theme_bw()
    if (!is.null(res$voom_line)) p <- p + ggplot2::geom_line(data = data.frame(x = res$voom_line$x, y = res$voom_line$y), colour = "red", linewidth = 0.9)
    return(p)
  }
  NULL
}
