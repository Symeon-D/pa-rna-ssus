# ======================= 2. FILTER & NORMALIZE (raw counts) =======================
# State (declared in server_data.R): cnt_filt = filtered raw counts, nf_rv = result of norm_counts().
# filt_rv / norm_rv hold the matching log2 matrices, so every later tab keeps using final_expr().

output$norm_side_ui <- renderUI({
  app_gen()
  if (!count_mode())
    return(tagList(helpText("Filtering and normalization need raw counts. Your input type is a pre-normalised table, which is used as it is."),
                   hr(), uiOutput("qc_opts_ui")))
  tagList(
    h4("A. Low-count filter"),
    selectInput("flt_method", "Method", c("DESeq2 recipe: count >= N in the smallest group's number of samples" = "deseq2",
                                          "edgeR filterByExpr" = "edger"), selected = "deseq2"),
    conditionalPanel("input.flt_method == 'edger'",
      helpText("Keeps genes with enough counts (as CPM) in at least as many samples as the smallest group."),
      numericInput("flt_min_count", "Min count (in the CPM-equivalent)", 10, min = 0, step = 1),
      numericInput("flt_min_total", "Min total count over all samples", 15, min = 0, step = 5),
      numericInput("flt_min_prop", "Min proportion", 0.7, min = 0.1, max = 1, step = 0.05)),
    conditionalPanel("input.flt_method == 'deseq2'",
      helpText("keep <- rowSums(counts >= N) >= min(table(group))"),
      numericInput("flt_n_count", "N (min raw count)", 10, min = 0, step = 1)),
    uiOutput("flt_preview_msg"),
    actionButton("run_cnt_filter", "Apply filter", class = "btn-primary"),
    actionButton("reset_cnt_filter", "Remove filter"),
    textOutput("cnt_filter_msg"),
    hr(),
    h4("B. Normalization"),
    selectInput("norm_method", "Method", NORM_CHOICES),
    uiOutput("norm_note_ui"),
    actionButton("apply_norm", "Normalize", class = "btn-success"),
    actionButton("reset_norm", "Remove normalization"),
    hr(), uiOutput("qc_opts_ui"))
})

output$norm_note_ui <- renderUI({ req(input$norm_method); helpText(NORM_NOTES[[input$norm_method]]) })

output$norm_main_ui <- renderUI({
  app_gen()
  tabs <- list(
    tabPanel("QC plots", br(), uiOutput("nm_msg"), uiOutput("qc_grid_ui")),
    tabPanel("Outlier detection", br(),
      uiOutput("out_msg"),
      fluidRow(
        column(3, wellPanel(
          helpText("VST (counts) or the log values -> PCA on the most variable genes (set in the QC plot options, ",
                   "'Top variable genes for PCA') -> robust Mahalanobis distance (MCD) on the first PCs."),
          numericInput("out_k", "Number of PCs used", 3, min = 2, max = 10, step = 1),
          actionButton("out_run", "Detect outliers", class = "btn-primary"),
          hr(),
          numericInput("out_alpha", "Significance level (cutoff = chi-square at 1 - level)", 0.025, min = 0.0001, max = 0.5, step = 0.005),
          uiOutput("out_remove_ui"))),
        column(9,
          plotOutput("out_plot", height = "360px"),
          plotOutput("out_scores", height = "360px"),
          h5("Flagged samples"), tableOutput("out_table")))))
  do.call(tabsetPanel, c(list(id = "norm_tabs", selected = "QC plots"), tabs))
})

# ---- filter ----
cnt_input <- reactive({ req(count_mode()); cnt_filt() %||% counts_aligned() })
flt_keep <- reactive({
  req(count_mode()); cn <- counts_aligned()
  g <- sample_meta()[colnames(cn), "Group"]
  if (identical(input$flt_method, "deseq2")) {
    n <- input$flt_n_count; req(is.numeric(n), !is.na(n))
    return(filter_min_group(cn, g, n))
  }
  mc <- input$flt_min_count; mt <- input$flt_min_total; mp <- input$flt_min_prop
  req(is.numeric(mc), is.numeric(mt), is.numeric(mp), !is.na(mc), !is.na(mt), !is.na(mp))
  filter_low_counts(cn, g, mc, mt, mp)
})
output$flt_preview_msg <- renderUI({
  k <- flt_keep()
  helpText(sprintf("With these settings %d of %d genes (%.0f%%) would be kept.", sum(k), length(k), 100 * mean(k)))
})

observeEvent(input$run_cnt_filter, {
  tryCatch({
    cn <- counts_aligned(); keep <- flt_keep()
    if (sum(keep) < 10) stop("Fewer than 10 genes would remain: relax the thresholds.")
    cf <- cn[keep, , drop = FALSE]
    cnt_filt(cf); filt_rv(counts_to_logcpm(cf)); norm_rv(NULL); nf_rv(NULL); norm_label(NULL)
    filter_msg(sprintf("Kept %d of %d genes.", nrow(cf), nrow(cn)))
  }, error = function(e) showNotification(conditionMessage(e), type = "error"))
})
observeEvent(input$reset_cnt_filter, {
  cnt_filt(NULL); filt_rv(NULL); norm_rv(NULL); nf_rv(NULL); norm_label(NULL); filter_msg("Filter removed.")
})
output$cnt_filter_msg <- renderText(filter_msg())

# ---- normalization ----
observeEvent(input$apply_norm, {
  req(count_mode())
  withProgress(message = "Normalizing...", value = 0.5, {
    r <- tryCatch(norm_counts(cnt_input(), input$norm_method), error = function(e) e)
  })
  if (inherits(r, "error")) return(showNotification(paste("Normalization:", conditionMessage(r)), type = "error", duration = NULL))
  nf_rv(r); norm_rv(r$values); norm_label(names(NORM_CHOICES)[match(r$method, NORM_CHOICES)])
})
observeEvent(input$reset_norm, { nf_rv(NULL); norm_rv(NULL); norm_label(NULL) })

# ---- diagnostics ----
output$nm_msg <- renderUI({
  r <- nf_rv()
  if (is.null(r)) helpText("The density and RLE plots show the current data (filter applied if any). Choose a method and press 'Normalize' to see the effect.")
  else helpText(paste0("Applied: ", norm_label(), ". Values are on the scale: ", r$scale, ". ", r$note))
})
before_vals <- reactive(counts_to_logcpm(cnt_input()))
# current state of the data for the density / RLE plots in the QC grid: normalised values when applied, else the filtered counts as log2 CPM
qc_norm_vals <- reactive({
  r <- nf_rv()
  if (!is.null(r)) list(v = qc_sort(r$values), title = paste("After:", norm_label()), xlab = r$scale)
  else list(v = qc_sort(counts_to_logcpm(cnt_input())), title = if (is.null(cnt_filt())) "Before filter and normalization (log2 CPM)" else "Filtered, not normalized (log2 CPM)", xlab = "log2 CPM")
})
nm_tbl <- reactive({
  cn <- cnt_input(); d <- data.frame(Sample = colnames(cn), Group = unname(grp_vec()[colnames(cn)]),
                                     LibrarySize = colSums(cn), stringsAsFactors = FALSE)
  r <- nf_rv()
  if (!is.null(r)) { d$Factor <- unname(r$factors[d$Sample]); if (all(is.finite(d$Factor))) d$EffectiveLibrarySize <- d$LibrarySize * d$Factor }
  d
})
output$nm_table <- renderTable(nm_tbl(), digits = 3)
output$dl_nm_table <- downloadHandler("normalization_factors.csv", function(file) utils::write.csv(nm_tbl(), file, row.names = FALSE))
