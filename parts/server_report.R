# Methods report download (Phase 7): Markdown with data, processing, DE settings, package versions and all app inputs.
# Runs inside server(); everything is read defensively because the user may download at any stage of the analysis.
safe <- function(expr) tryCatch(suppressWarnings(expr), error = function(e) NULL)

report_info <- function() {
  r <- safe(de_res())
  fm <- safe(filter_msg()); fm <- if (length(fm) && nzchar(fm)) fm else NULL
  info <- list(
    time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    mode = safe(if (count_mode()) "raw counts" else "pre-normalised table"),
    organism = safe(ORGANISMS[[input$organism]]$label),
    n_samples = safe(ncol(final_expr())),
    excluded = safe({ e <- excluded(); if (length(e)) paste0(length(e), " (", paste(e, collapse = ", "), ")") else NULL }),
    n_genes_raw = safe(nrow(counts_base())), hidden = safe(if (length(excl_gene())) length(excl_gene())),
    filter = fm, norm = safe(norm_label()),
    outlier = safe(sprintf("top %s variable genes, robust Mahalanobis (MCD), chi-square cut-off", pca_n())),
    design = safe(if (length(input$de_covs)) paste("group +", paste(input$de_covs, collapse = " + ")) else "group"),
    engine = r$engine, test = r$test, fc = safe(input$de_fc), shrink = if (identical(r$engine, "DESeq2")) safe(input$de_shrink) else NULL,
    contrasts = c(r$single_names, r$ftest_names),
    enrich = safe(paste0("organism ", input$ora_org, "; id type ", ora_id_type(), "; background ", input$ora_bg,
                         "; methods ", paste(input$ora_method, collapse = "/")))
  )
  if (!is.null(r)) {
    m <- safe(dt_matrix(r$dt))
    if (!is.null(m)) info$de_counts <- as.list(setNames(colSums(abs(m) > 0, na.rm = TRUE), colnames(m)))
  }
  info
}

output$dl_report <- downloadHandler(
  filename = function() paste0("parnassus_report_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".md"),
  content = function(file) {
    txt <- build_methods_report(report_info(), clean_inputs(reactiveValuesToList(input)),
                                session_text = utils::capture.output(print(utils::sessionInfo())))
    writeLines(txt, file, useBytes = TRUE)
  })
