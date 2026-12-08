# ======================= RESET WHEN NEW DATA ARRIVES =======================
# Loaded last: clears every downstream result when the data source changes.
observeEvent(list(input$expr_file, input$star_files, input$salmon_zip, input$input_mode, input$meta_file, input$load_demo,
                  input$salmon_level, input$salmon_annot, input$gencode_release, input$tx2gene_file),
             ignoreInit = TRUE, {
  if (!is.null(job$proc) && job$proc$is_alive()) { job$stopped <- TRUE; job$proc$kill_tree() }
  filt_rv(NULL); norm_rv(NULL); imp_rv(NULL); norm_label(NULL); imp_label(NULL); filter_msg("")
  qc$sel <- NULL; qc$bar <- qc$box <- qc$pca <- qc$venn <- NULL
  cnt_filt(NULL); nf_rv(NULL)
  de_res(NULL); contrasts_rv(contrasts_rv()[0, ])
  pre_subsets(list()); custom_subsets(list())
  ora_dir(NULL); ora_sets_run(character(0))
  gsea_all(NULL); gsea_dir(NULL); gsea_stats(NULL); gsea_run(NULL); flame_ws(NULL); flame_status(NULL)
  sva_res(NULL); vp_pre(NULL); vp_post(NULL); post_res(NULL)
  expr_work(NULL); meta_work(NULL)
  # heatmap auto-fit state: new data returns every control to automatic mode (fixes stale manual flags)
  cell_auto$on <- TRUE; leg_auto$on <- TRUE
  size_auto$w <- TRUE; size_auto$h <- TRUE
  font_auto$col <- TRUE; font_auto$grp <- TRUE; font_auto$gene <- TRUE
  rm(list = ls(ph), envir = ph)
  app_gen(app_gen() + 1)      # re-creates tabs 2-6 and the data-page options with default values
})


# ======================= SAMPLES REMOVED / RESTORED =======================
# The matched sample list changes: pipeline stages restart from the raw (reduced) data and every result is cleared.
observeEvent(list(excluded(), excl_gene()), ignoreInit = TRUE, {
  if (!is.null(job$proc) && job$proc$is_alive()) { job$stopped <- TRUE; job$proc$kill_tree() }
  filt_rv(NULL); norm_rv(NULL); imp_rv(NULL); norm_label(NULL); imp_label(NULL); filter_msg(""); norm_skip_msg(character(0))
  cnt_filt(NULL); nf_rv(NULL)
  de_res(NULL); pre_subsets(list()); custom_subsets(list())
  ora_dir(NULL); ora_sets_run(character(0)); gsea_all(NULL); gsea_dir(NULL); gsea_stats(NULL); gsea_run(NULL); flame_ws(NULL); flame_status(NULL)
  sva_res(NULL); vp_pre(NULL); vp_post(NULL); post_res(NULL)
  out_res(NULL)
  md <- tryCatch(sample_meta()[setdiff(all_matched(), excluded()), , drop = FALSE], error = function(e) NULL)
  if (!is.null(md)) {
    cnt <- table(md$Group); small <- names(cnt)[cnt < 2]
    if (length(small))
      showNotification(paste0("Warning: group(s) with fewer than 2 samples: ", paste(small, collapse = ", ")), type = "warning", duration = 10)
  }
})
observeEvent(list(input$expr_file, input$star_files, input$salmon_zip, input$input_mode, input$meta_file, input$load_demo), ignoreInit = TRUE, {
  excluded(character(0)); out_res(NULL); norm_skip_msg(character(0)); excl_gene_rv(list(src = NULL, names = character(0)))
})
