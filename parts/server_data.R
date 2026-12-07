# ======================= 1. DATA & QC =======================
COUNT_MODES <- c("counts", "featurecounts", "star", "salmon_zip")
in_mode <- reactive(input$input_mode %||% "counts")
count_mode <- reactive(in_mode() %in% COUNT_MODES)          # raw counts available (QC on counts, DE on counts later)

demo_on <- reactiveVal(FALSE)
demo_cache <- reactive(make_demo_counts())
observeEvent(input$load_demo, { demo_on(TRUE); updateSelectInput(session, "input_mode", selected = "counts") })   # the demo is a count table: switch the input type so every option fits
observeEvent(input$expr_file, demo_on(FALSE), ignoreInit = TRUE)
observeEvent(input$star_files, demo_on(FALSE), ignoreInit = TRUE)
observeEvent(input$salmon_zip, demo_on(FALSE), ignoreInit = TRUE)
observeEvent(input$meta_file, demo_on(FALSE), ignoreInit = TRUE)
observeEvent(input$input_mode, demo_on(FALSE), ignoreInit = TRUE)

det_fmt <- reactiveVal("")
id_label <- reactiveVal("Names")          # name of the gene column in the user's file
# tables / downloads show the real column name instead of a generic one
as_names <- function(df) { if ("Gene" %in% names(df)) names(df)[names(df) == "Gene"] <- id_label(); df }

# table with one row per gene (count table / pre-normalised table): read once, shared by the id-column selector and the readers
count_df <- reactive({
  req(input$expr_file)
  tryCatch(read_table_any(input$expr_file$datapath, input$expr_file$name),
           error = function(e) read_fail("table", conditionMessage(e)))
})

output$input_ui <- renderUI({
  switch(in_mode(),
    counts = , norm = , featurecounts = fileInput("expr_file", switch(in_mode(),
        counts = "Raw count table (genes x samples)", featurecounts = "featureCounts output file",
        norm = "Pre-normalised table"), width = "100%",
        accept = c(".csv", ".tsv", ".txt", ".xlsx", ".xls")),
    star = tagList(
      fileInput("star_files", "STAR ReadsPerGene.out.tab files (one per sample)", multiple = TRUE, width = "100%"),
      selectInput("star_strand", "Strandedness", c("auto-detect" = "auto", "unstranded" = "unstranded",
                                                    "forward (column 3)" = "forward", "reverse (column 4)" = "reverse"))),
    salmon_zip = tagList(
      fileInput("salmon_zip", "Zip of the Salmon output folder (one sub-folder per sample, each with quant.sf)",
                accept = ".zip", width = "100%"),
      helpText("Tip: leave out aux_info/bootstrap when zipping to keep the file small."),
      salmon_opts_ui()),
    NULL)
})
salmon_opts_ui <- function() {
  rel <- gencode_releases(isolate(input$organism) %||% "mouse")
  tagList(
  radioButtons("salmon_level", "Summarise to", c("Genes" = "gene", "Transcripts" = "transcript"), inline = TRUE),
  selectInput("salmon_annot", "Gene annotation", c(if (length(rel)) c("GENCODE (bundled with the app)" = "gencode"),
                                                  "OrgDb of the organism (Ensembl ids)" = "orgdb"),
              selected = if (length(rel)) "gencode" else "orgdb"),
  conditionalPanel("input.salmon_annot == 'gencode'",
    selectInput("gencode_release", "GENCODE release", c("auto (best match to your files)" = "auto", rel))),
  fileInput("tx2gene_file", "Transcript-to-gene table (optional, overrides the annotation)", width = "100%"))
}
observeEvent(input$organism, {
  rel <- gencode_releases(input$organism)
  updateSelectInput(session, "salmon_annot", choices = c(if (length(rel)) c("GENCODE (bundled with the app)" = "gencode"),
                                                          "OrgDb of the organism (Ensembl ids)" = "orgdb"),
                    selected = if (length(rel)) "gencode" else "orgdb")
  updateSelectInput(session, "gencode_release", choices = c("auto (best match to your files)" = "auto", rel))
}, ignoreInit = TRUE)

output$log2_ui <- renderUI({
  switch(in_mode(),
    norm = checkboxInput("log2", "log2(x + 1) transform (tick for CPM / TPM that are not on a log scale)", FALSE),
    tagList(
      checkboxInput("to_symbol", "Convert Ensembl / Entrez ids to gene symbols", FALSE),
      helpText("Counts of ids that map to the same symbol are added up (Salmon / GENCODE: genes sharing a symbol stay separate, the Ensembl id is appended).")))
})

output$gene_col_ui <- renderUI({
  if (demo_on()) return(NULL)
  if (in_mode() %in% c("counts", "norm")) {
    req(input$expr_file); d <- count_df(); cn <- names(d)
    chr <- which(!vapply(d, is.numeric, logical(1)))
    return(selectInput("gene_col", "Column holding gene ids",
                       setNames(seq_along(cn), ifelse(nzchar(cn), cn, "(unnamed first column)")),
                       selected = if (length(chr)) chr[1] else 1))
  }
  NULL
})
read_fail <- function(what, msg) {
  showNotification(paste0("Could not read the ", what, ": ", msg), type = "error", duration = NULL)
  req(FALSE)       # stop quietly - the app stays responsive
}

# ---------------- Salmon (zip of the sample folders) ----------------
salmon_raw <- reactiveVal(NULL)         # the quant files, read once (transcript level + QC files)
salmon_root <- reactiveVal(NULL)
session$onSessionEnded(function() { r <- isolate(salmon_root()); if (!is.null(r) && grepl("^salmon_", basename(r))) unlink(r, recursive = TRUE) })

# the options (genes / transcripts, annotation, release, tx2gene table) are applied in memory to salmon_raw()
salmon_res <- reactive({
  raw <- salmon_raw(); req(raw)
  t2g <- NULL
  if (!is.null(input$tx2gene_file)) {
    t2g <- tryCatch(read_tx2gene(input$tx2gene_file$datapath, input$tx2gene_file$name), error = function(e) e)
    if (inherits(t2g, "error")) { showNotification(paste("tx2gene table:", conditionMessage(t2g)), type = "error", duration = NULL); req(FALSE) }
  }
  gcr <- if (is.null(t2g) && identical(input$salmon_annot, "gencode")) (input$gencode_release %||% "auto") else NULL
  r <- tryCatch(salmon_summarise(raw, organism = input$organism, tx2gene = t2g, level = input$salmon_level %||% "gene", gencode_release = gcr),
                error = function(e) e)
  if (inherits(r, "error")) { showNotification(paste("Salmon:", conditionMessage(r)), type = "error", duration = NULL); req(FALSE) }
  showNotification(r$note, type = "message")
  r
})
observeEvent(input$salmon_zip, {
  old <- salmon_root(); if (!is.null(old) && grepl("^salmon_", basename(old))) unlink(old, recursive = TRUE)
  td <- tempfile("salmon_")
  ok <- tryCatch({ unzip_salmon(input$salmon_zip$datapath, td); TRUE }, error = function(e) {
    showNotification(paste("Zip file:", conditionMessage(e)), type = "error", duration = NULL); FALSE })
  if (!ok) { salmon_raw(NULL); salmon_root(NULL); return() }
  salmon_root(td)
  raw <- withProgress(message = "Reading Salmon files...", value = 0.5, tryCatch(read_salmon_raw(td), error = function(e) e))
  if (inherits(raw, "error")) { salmon_raw(NULL); return(showNotification(paste("Salmon:", conditionMessage(raw)), type = "error", duration = NULL)) }
  salmon_raw(raw)
})
observeEvent(input$input_mode, { salmon_raw(NULL) }, ignoreInit = TRUE)

# ---------------- counts (raw, genes x samples) ----------------
counts_read <- reactive({
  md <- in_mode()
  if (!(md %in% COUNT_MODES)) return(NULL)
  if (demo_on()) { det_fmt("demo data (simulated counts)"); id_label("Gene"); return(demo_cache()$counts) }
  # inputs are checked OUTSIDE tryCatch: req() signals a (silent) error that must not be caught as a read failure
  switch(md,
    counts = { req(input$expr_file); req(input$gene_col); req(nzchar(input$gene_col)) },
    featurecounts = req(input$expr_file),
    star = { req(input$star_files); req(input$star_strand) },
    req(salmon_res()))
  r <- tryCatch(switch(md,
    counts = { d <- count_df(); gc <- as.integer(input$gene_col)
               x <- table_to_counts(d, gc)
               list(counts = x$counts, id_name = names(d)[gc], note = "Count table",
                    extra = if (length(x$annot_cols)) paste("Annotation columns ignored:", paste(x$annot_cols, collapse = ", ")))},
    featurecounts = read_featurecounts(input$expr_file$datapath, input$expr_file$name),
    star = read_star_counts(input$star_files$datapath, input$star_files$name, input$star_strand),
    salmon_res()), error = function(e) e)
  if (inherits(r, "error")) { det_fmt(""); read_fail("count data", conditionMessage(r)) }
  m <- r$counts
  if (nrow(m) < 2 || ncol(m) < 2) { det_fmt(""); read_fail("count data", "it contains fewer than 2 genes or samples.") }
  det_fmt(paste(c(r$note, r$extra), collapse = " | "))
  id_label(if (!is.null(r$id_name) && nzchar(r$id_name)) r$id_name else "Gene")
  w <- check_counts(m, integer_check = in_mode() != "salmon_zip")      # Salmon estimates are fractional by nature
  if (length(w)) showNotification(paste(w, collapse = " "), type = "warning", duration = 15)
  if (isTRUE(input$to_symbol)) {
    if (!is.null(r$symbol_map)) {              # GENCODE ids: genes are never summed, a shared symbol gets the Ensembl id appended
      rownames(m) <- tryCatch(unique_symbols(rownames(m), input$organism, r$symbol_map), error = function(e) {
        showNotification(paste("Gene symbols:", conditionMessage(e)), type = "warning"); rownames(m) })
    } else {
      sym <- tryCatch(ids_to_symbol(rownames(m), input$organism, r$symbol_map), error = function(e) {
        showNotification(paste("Gene symbols:", conditionMessage(e)), type = "warning"); rownames(m) })
      m <- aggregate_counts(m, sym)
    }
  }
  m
})

# gene_id (with version) and symbol of every row of the count table (Salmon + GENCODE only)
gene_info <- reactive({
  if (in_mode() != "salmon_zip" || demo_on()) return(NULL)
  r <- salmon_res(); if (is.null(r$symbol_map)) return(NULL)
  ids <- rownames(r$counts)
  if (!all(ids %in% names(r$gene_full)) && !any(ids %in% names(r$gene_full))) return(NULL)
  full <- unname(r$gene_full[ids]); full[is.na(full)] <- ids[is.na(full)]
  sym <- ids_to_symbol(ids, input$organism, r$symbol_map)
  row <- if (isTRUE(input$to_symbol)) unique_symbols(ids, input$organism, r$symbol_map) else ids
  data.frame(row = row, gene_id = full, symbol = sym, stringsAsFactors = FALSE)
})

# average transcript length per gene and sample (tximport 'length'): the offsets DESeq2 uses for Salmon data (DESeqDataSetFromTximport)
len_read <- reactive({
  if (in_mode() != "salmon_zip" || demo_on()) return(NULL)
  r <- salmon_res(); L <- r$length; if (is.null(L) || !is.matrix(L)) return(NULL)
  if (isTRUE(input$to_symbol)) {
    if (!is.null(r$symbol_map)) rownames(L) <- tryCatch(unique_symbols(rownames(L), input$organism, r$symbol_map), error = function(e) rownames(L))
    else {                                             # genes merged to one symbol: mean length of the merged genes
      sym <- tryCatch(ids_to_symbol(rownames(L), input$organism, r$symbol_map), error = function(e) rownames(L))
      S <- rowsum(L, sym); L <- S / as.vector(table(sym)[rownames(S)])
    }
  }
  rename_cols(L)
})
# the length matrix in the row / column order of a count matrix (NULL when something is missing)
len_for <- function(cnt) {
  L <- tryCatch(len_read(), error = function(e) NULL)
  if (is.null(L) || !all(rownames(cnt) %in% rownames(L)) || !all(colnames(cnt) %in% colnames(L))) return(NULL)
  L[rownames(cnt), colnames(cnt), drop = FALSE]
}

# expression column names -> sample names of the sample sheet (generic rules, see functions/sample_match.R)
col_match <- reactive({
  m <- tryCatch(if (in_mode() == "norm") norm_read() else counts_read(), error = function(e) NULL)
  d <- tryCatch(meta_raw(), error = function(e) NULL)
  if (is.null(m) || is.null(d)) return(NULL)
  match_sample_names(colnames(m), d, prefer = input$sample_col)
})
# the sample sheet column that matched best becomes the sample-name column
observeEvent(col_match(), {
  b <- col_match()$by
  if (!is.null(b) && !is.na(b) && !identical(b, isolate(input$sample_col))) updateSelectInput(session, "sample_col", selected = b)
})
rename_cols <- function(m) {
  cm <- col_match(); if (is.null(cm) || cm$n == 0) return(m)
  nn <- cm$map[colnames(m)]; ok <- !is.na(nn)
  colnames(m)[ok] <- unname(nn[ok]); m
}
counts_base <- reactive({
  m <- counts_read(); if (is.null(m)) return(NULL)
  rename_cols(m)
})

# Salmon QC table with the sample names of the sample sheet (the same renaming as the expression columns)
salmon_qc <- reactive({
  q <- salmon_res()$qc; cm <- col_match()
  if (is.null(cm) || cm$n == 0) return(q)
  old <- q$Sample; nn <- cm$map[old]; new <- ifelse(is.na(nn), old, unname(nn)); m <- setNames(new, old)
  fld <- attr(q, "fld"); found <- attr(q, "found")
  q$Sample <- new
  if (length(fld)) names(fld) <- unname(m[names(fld)])
  attr(q, "fld") <- fld; attr(q, "found") <- found; q
})

# the matrix every downstream tab sees: log2-CPM of the counts (until the filtering / normalization step exists)
norm_read <- reactive({
  if (demo_on()) { det_fmt("demo data (simulated, log2 CPM)"); id_label("Gene"); return(counts_to_logcpm(demo_cache()$counts)) }
  req(input$expr_file); req(input$gene_col); req(nzchar(input$gene_col))
  d <- count_df()
  x <- tryCatch(table_to_counts(d, as.integer(input$gene_col)), error = function(e) e)
  if (inherits(x, "error")) read_fail("table", conditionMessage(x))
  det_fmt("pre-normalised table"); id_label(names(d)[as.integer(input$gene_col)])
  m <- x$counts
  if (isTRUE(input$log2)) m <- log2(m + 1)
  m
})
expr_base <- reactive({
  if (in_mode() == "norm") return(rename_cols(norm_read()))
  counts_to_logcpm(counts_base())
})

meta_base <- reactive({
  if (demo_on()) return(demo_cache()$meta)
  if (is.null(input$meta_file) && in_mode() == "salmon_zip" && !is.null(salmon_res())) return(salmon_res()$meta)
  if (is.null(input$meta_file)) {              # no sample info file: the table is built in the app, starting from the expression columns
    m <- tryCatch(if (in_mode() == "norm") norm_read() else counts_read(), error = function(e) NULL)
    req(m); return(data.frame(Sample = colnames(m), stringsAsFactors = FALSE))
  }
  d <- tryCatch(read_table_any(input$meta_file$datapath, input$meta_file$name), error = function(e) e)
  if (inherits(d, "error")) read_fail("sample info file", conditionMessage(d))
  if (ncol(d) < 2 || nrow(d) < 2) read_fail("sample info file", "it needs a sample-name column and at least one variable column.")
  d
})

output$sample_col_ui <- renderUI({
  req(meta_raw())
  cn <- colnames(meta_raw())
  keep <- isolate(input$sample_col)
  selectInput("sample_col", "Column holding sample names", cn,
              selected = if (!is.null(keep) && keep %in% cn) keep else if ("Sample" %in% cn) "Sample" else cn[1])
})

other_cols <- reactive({
  req(meta_raw(), input$sample_col)
  setdiff(colnames(meta_raw()), input$sample_col)
})

output$group_vars_ui <- renderUI({
  req(other_cols())
  oc <- other_cols()
  sel <- if (demo_on()) intersect(c("Genotype", "Condition"), oc) else oc[1]
  keep <- isolate(input$group_vars); if (length(keep) && all(keep %in% oc)) sel <- keep
  selectizeInput("group_vars", "Variable(s) defining the group (one or more)",
                 choices = oc, multiple = TRUE, selected = sel,
                 options = list(plugins = list("remove_button")))
})

sample_meta <- reactive({
  req(meta_raw(), input$sample_col, input$group_vars)
  md <- meta_raw()
  req(input$sample_col %in% colnames(md))
  gvs <- intersect(input$group_vars, colnames(md))      # a selection left over from the previous file is ignored
  req(length(gvs) > 0)
  md$Sample <- as.character(md[[input$sample_col]])
  gv <- md[, gvs, drop = FALSE]
  md$Group <- do.call(paste, c(lapply(gv, as.character), sep = " "))   # single space
  md <- md[!duplicated(md$Sample), ]
  rownames(md) <- md$Sample
  md
})

# samples removed from the analysis (Sample info tab, or the rMd outlier tab). Removing them here, where the
# expression columns are matched to the sample info, makes EVERY tab ignore them.
excluded <- reactiveVal(character(0))
all_matched <- reactive({
  req(expr_raw(), sample_meta())
  intersect(colnames(expr_raw()), rownames(sample_meta()))
})
# order of the groups (changed with the arrows in the Sample info tab): the samples of every plot follow it
group_order_rv <- reactiveVal(character(0))
common <- reactive({
  cs <- setdiff(all_matched(), excluded())
  validate(need(length(cs) > 1, if (length(all_matched()) > 1 && length(excluded()))
                  "Fewer than two samples are left: restore some samples in the 'Sample info' tab."
                else "No overlap between expression column names and sample names."))
  cs
})

observeEvent(input$excl_restore_all, excluded(character(0)))
output$excl_status <- renderUI({
  ex <- excluded()
  am <- tryCatch(all_matched(), error = function(e) character(0)); req(length(am) > 0)
  md <- sample_meta()
  cnt_all <- table(md[am, "Group"]); cnt <- table(factor(md[setdiff(am, ex), "Group"], levels = names(cnt_all)))
  small <- names(cnt)[cnt < 2]
  tagList(
    if (length(ex)) tags$p(tags$b(sprintf("Removed from the analysis (%d): ", length(ex))), paste(ex, collapse = ", "))
    else tags$p(style = "color:#777;", "No sample is removed."),
    if (length(small))
      div(class = "alert alert-warning", style = "padding:6px; font-size:12px;",
          "Group(s) with fewer than 2 samples: ", paste0(small, " (", cnt[small], ")", collapse = ", "),
          ". Statistics that need replicates (limma contrasts, rMd, ...) cannot use them."))
})

output$data_status <- renderUI({
  req(expr_raw(), sample_meta())
  m <- expr_raw()
  tagList(
    if (nzchar(det_fmt())) tags$p(tags$b("Detected format: "), det_fmt()),
    tags$p(sprintf("%d %s x %d columns | %d samples matched with sample info | %d groups%s",
                   nrow(m), "genes", ncol(m), length(common()),
                   length(unique(sample_meta()[common(), "Group"])),
                   ".")),
    helpText("The table shows log2 CPM values computed from the counts (raw counts are used for the QC plots)."),
    { cm <- col_match()
      if (!is.null(cm) && cm$n > 0) {
        was <- names(cm$map)[!is.na(cm$map)]; chg <- was[was != cm$map[was]]
        tags$p(style = "color:#31708f;", sprintf("Sample matching: %d of %d expression columns matched to the sample sheet column '%s'.", cm$n, length(cm$map), cm$by),
               if (length(chg)) paste0(" Renamed, e.g. ", paste0(head(chg, 2), " \u2192 ", head(cm$map[chg], 2), collapse = "; "), "."))
      } },
    lapply(salmon_res()$warnings, function(w) div(class = "alert alert-warning", style = "padding:6px; font-size:12px;", w)),
    if (length(setdiff(colnames(m), rownames(sample_meta()))))
      tags$p(style = "color:#a94442;", "Not in sample info: ",
             paste(head(setdiff(colnames(m), rownames(sample_meta())), 6), collapse = ", ")))
})

# ---------------- group colours (set here, used by QC and heatmap) ----------------
group_levels_all <- reactive({
  lv <- unique(sample_meta()[common(), "Group"]); ord <- group_order_rv()
  c(intersect(ord, lv), setdiff(lv, ord))                      # the order set in the Sample info tab
})

output$group_colors_ui <- renderUI({
  lv <- group_levels_all(); d <- auto_colors(lv)
  tagList(h4("Group colours"),
          div(style = "display:flex; flex-wrap:wrap; gap:8px;",
              lapply(seq_along(lv), function(i)
                div(style = "width:48%;", colourInput(paste0("gcol_", i), lv[i], d[[i]])))))
})
group_colors_all <- reactive({
  lv <- group_levels_all(); d <- auto_colors(lv)
  setNames(vapply(seq_along(lv), function(i) input[[paste0("gcol_", i)]] %||% d[[i]], character(1)), lv)
})

# ---------------- pipeline state ----------------
# genes hidden by the user (eye icon in the expression table, e.g. rRNA / mitochondrial / spike-in genes).
# They stay in the table (faded) but every downstream stage starts without them: the raw counts lose the rows,
# so library sizes, filtering, normalization and the statistics never see them. Kept with the key of the file they belong
# to, so a new file / log2 change discards them.
excl_gene_rv <- reactiveVal(list(src = NULL, names = character(0)))
excl_gene <- reactive({
  s <- excl_gene_rv()
  if (identical(s$src, stage_key(expr_base()))) s$names else character(0)
})
expr_edited <- reactive({ w <- expr_work(); !is.null(w) && identical(attr(w, "src"), stage_key(expr_base())) })
raw_aligned <- reactive({
  # count inputs: log2 CPM of the counts that are left (CPM is computed without the hidden genes), unless the table was edited by hand
  m <- if (count_mode() && !expr_edited()) counts_to_logcpm(counts_aligned())
       else { m <- expr_raw()[, common(), drop = FALSE]; m[!(rownames(m) %in% excl_gene()), , drop = FALSE] }
  validate(need(nrow(m) > 1, "Fewer than two genes are left: restore some genes in the 'Expression data' tab."))
  m
})
filt_rv <- reactiveVal(NULL); norm_rv <- reactiveVal(NULL); imp_rv <- reactiveVal(NULL)
norm_label <- reactiveVal(NULL); imp_label <- reactiveVal(NULL); filter_msg <- reactiveVal("")
cnt_filt <- reactiveVal(NULL); nf_rv <- reactiveVal(NULL)   # filtered raw counts; normalization result (server_norm.R)
norm_skip_msg <- reactiveVal(character(0))       # "Normalization skipped: ..." shown in the status bar

observeEvent(raw_aligned(), {
  filt_rv(NULL); norm_rv(NULL); imp_rv(NULL); norm_skip_msg(character(0))
  norm_label(NULL); imp_label(NULL); filter_msg(""); cnt_filt(NULL); nf_rv(NULL)
})

final_expr <- reactive(imp_rv() %||% norm_rv() %||% filt_rv() %||% raw_aligned())

status_ui <- renderUI({
  req(raw_aligned())
  dimtxt <- function(m) sprintf("%d x %d", nrow(m), ncol(m))
  sv_now <- tryCatch(sva_sv_df(), error = function(e) NULL)
  badge <- function(txt, on) tags$span(class = paste("label", if (on) "label-success" else "label-default"),
                                       style = "margin-right:4px; font-size:12px;", txt)
  tags$div(style = "margin-bottom:10px;",
    badge(paste("Raw", dimtxt(raw_aligned())), TRUE), "\u2192",
    badge(if (is.null(filt_rv())) "Filter: not applied" else paste("Filtered", dimtxt(filt_rv())), !is.null(filt_rv())), "\u2192",
    badge(if (is.null(norm_rv())) "Normalization: not applied" else paste("Normalized:", norm_label()), !is.null(norm_rv())), "\u2192",
    badge(if (is.null(sv_now)) "SVs: none" else paste("SVs:", paste(colnames(sv_now), collapse = ", ")), !is.null(sv_now)),
    if (length(excluded()))
      tags$span(class = "label label-warning", style = "margin-left:4px; font-size:12px;",
                sprintf("%d sample(s) removed", length(excluded()))),
    if (length(excl_gene()))
      tags$span(class = "label label-warning", style = "margin-left:4px; font-size:12px;",
                sprintf("%d gene(s) hidden", length(excl_gene()))),
    if (length(norm_skip_msg()))
      tags$span(class = "label label-danger", style = "margin-left:4px; font-size:12px;", norm_skip_msg()),
    tags$small(style = "color:#777; margin-left:8px;", "Downstream tabs use the latest stage."))
})
for (id in c("pipeline_status_data", "pipeline_status_norm", "pipeline_status_sva", "pipeline_status_de"))
  output[[id]] <- status_ui

# ---------------- QC plots: created automatically, laid out as a 2 x 2 grid ----------------
data_ready <- reactive(tryCatch({ expr_raw(); sample_meta(); common(); TRUE }, error = function(e) FALSE))

output$qc_stage_ui <- renderUI({
  ch <- c("Raw" = "raw", if (!is.null(filt_rv())) c("Filtered" = "filtered"))
  radioButtons("qc_stage", "Data shown in the QC plots", ch,
               selected = if (!is.null(filt_rv())) "filtered" else "raw", inline = TRUE)
})
# QC plots: samples in the order of the file (default) or grouped by group in the order set in the Sample info tab (button)
qc_by_group <- reactive(!identical(input$qc_order, "file"))        # the dropdown of the QC plot options (default: grouped)
output$qc_order_ui <- renderUI(selectInput("qc_order", "Order of the samples in the plots",
  c("Grouped, in the group order of the Sample info tab" = "group", "Order of the sample / expression file" = "file"), selected = "group"))
qc_sort <- function(m) {
  if (!qc_by_group()) return(m)
  g <- sample_meta()[colnames(m), "Group"]
  m[, order(match(g, group_levels_all())), drop = FALSE]
}
# raw counts of the samples in use (count inputs only) and the matrix behind the QC plots
counts_aligned <- reactive({
  cb <- counts_base(); req(!is.null(cb))
  cb <- cb[!(rownames(cb) %in% excl_gene()), intersect(common(), colnames(cb)), drop = FALSE]
  validate(need(nrow(cb) > 1, "Fewer than two genes are left: restore some genes in the 'Expression data' tab."))
  cb
})
grp_vec <- reactive({ md <- sample_meta(); setNames(factor(md$Group, levels = group_levels_all()), rownames(md)) })   # factor: every legend follows the group order of the Sample info tab
qc_matrix <- reactive({
  if (count_mode()) return(qc_sort(counts_to_logcpm(counts_aligned())))
  qc_sort(if (identical(input$qc_stage, "filtered") && !is.null(filt_rv())) filt_rv() else raw_aligned())
})
pca_n <- reactive({ n <- input$pca_top_n; if (is.null(n)) 500 else if (is.na(n)) Inf else max(3, n) })
# detection matrix for the Venn: a gene counts as detected where CPM >= threshold (count inputs), otherwise non-NA
venn_matrix <- reactive({
  if (!count_mode()) return(qc_matrix())
  m <- counts_aligned(); cpm <- t(t(m) / pmax(colSums(m), 1)) * 1e6
  d <- ifelse(cpm >= (input$venn_cpm %||% 1), 1, NA_real_); dimnames(d) <- dimnames(m); d
})

output$qc_opts_ui <- renderUI({
  app_gen()                      # re-created (defaults restored) whenever the app is reset
  req(data_ready())
  tagList(
    h4("QC plot options"),
    uiOutput("qc_order_ui"),
    uiOutput("qc_stage_ui"),
    h5("PCA"),
    numericInput("pca_top_n", "Top variable genes for PCA (blank = all)", 500, min = 3, step = 100),
    fluidRow(
      column(6, if (!count_mode()) selectInput("pca_mv", "Missing values", c("ppca", "nipals", "pcana"))),
      column(6, checkboxInput("pca_names", "Sample names", TRUE),
                checkboxInput("pca_ellipse", "Ellipses", FALSE))),
    h5("Venn (detected genes)"),
    if (count_mode()) numericInput("venn_cpm", "Detected = CPM >= ", 1, min = 0, step = 0.5),
    uiOutput("venn_groups_ui"),
    uiOutput("venn_titles_ui"),
    numericInput("venn_thr", "Detected in >= % of samples", 70, 0, 100, 5),
    sliderInput("venn_alpha", "Fill opacity", 0.1, 0.9, 0.45, step = 0.05),
    sliderInput("venn_font", "Overall font scale", 0.5, 3, 1, step = 0.1),
    numericInput("venn_count", "Number size (blank = auto)", NA, min = 1, step = 0.5),
    numericInput("venn_label", "Title size (blank = auto)", NA, min = 1, step = 0.5),
    sliderInput("venn_ratio", "Circle size vs numbers (higher = smaller circles)", 1, 3, 1.5, step = 0.1))
})

output$venn_groups_ui <- renderUI({
  lv <- unique(sample_meta()[common(), "Group"])
  selectizeInput("venn_groups", "Groups to compare (2-7)", choices = lv, multiple = TRUE,
                 selected = lv[seq_len(min(2, length(lv)))], options = list(maxItems = 7))
})
# one title box per circle; blank is allowed
output$venn_titles_ui <- renderUI({
  g <- input$venn_groups; req(length(g) > 0)
  tagList(lapply(seq_along(g), function(i)
    textInput(paste0("vt_", i), paste("Title of circle", i), value = g[i])))
})

qc <- reactiveValues(sel = NULL, bar = NULL, box = NULL, pca = NULL, venn = NULL)   # kept for the reset logic

qc_group_md <- reactive({ m <- qc_matrix(); sample_meta()[colnames(m), , drop = FALSE] })

qc_bar_path <- reactive({
  req(data_ready()); m <- qc_matrix()
  run_in_tmpdir(function() generate_barplot(m, qc_group_md(), group_colors_all(), plot_prefix = "qc",
                                            width = 4200, height = 2400, ceiling_num = 100))$files[1]
})
qc_box_path <- reactive({
  req(data_ready()); m <- qc_matrix()
  run_in_tmpdir(function() generate_boxplot(m, qc_group_md(), group_colors_all(), plot_prefix = "qc"))$files[1]
})
qc_pca_obj <- reactive({
  req(data_ready()); m <- qc_matrix()
  res <- tryCatch(
    my_plot_PCA_matrix(m, qc_group_md(), pca_method = "classic", top_n = if (is.infinite(pca_n())) "all" else pca_n(),
                       scale = FALSE, show_names = isTRUE(input$pca_names %||% TRUE),
                       add_ellipse = isTRUE(input$pca_ellipse), fill_ellipse = FALSE, grid_lines = FALSE,
                       width = 9, height = 7, output_path = tempfile(fileext = ".png"),
                       group_colors = group_colors_all(), color_by = "Group",
                       mv_handle = input$pca_mv %||% "ppca"),
    error = function(e) e)
  validate(need(!inherits(res, "error"), if (inherits(res, "error")) paste("PCA:", conditionMessage(res)) else ""))
  res$pca_plot
})
# Venn: reactive, redraws whenever any option changes
qc_venn_obj <- reactive({
  req(data_ready())
  m <- venn_matrix(); md <- qc_group_md()
  g <- input$venn_groups
  validate(need(length(g) >= 2, "Choose at least two groups for the Venn diagram."))
  titles <- vapply(seq_along(g), function(i) input[[paste0("vt_", i)]] %||% g[i], character(1))
  na_null <- function(x) if (is.null(x) || is.na(x)) NULL else x
  # group order follows the selection so titles match the circles
  mdv <- md[md$Group %in% g, , drop = FALSE]
  mdv$Group <- factor(mdv$Group, levels = g); mdv <- mdv[order(mdv$Group), ]; mdv$Group <- as.character(mdv$Group)
  res <- tryCatch(run_in_tmpdir(function() venn_of_detected(
    m, mdv, threshold = (input$venn_thr %||% 70) / 100, group_colors = group_colors_all(),
    group_labels = titles, filename = NULL,
    font_scale = input$venn_font %||% 1, count_size = na_null(input$venn_count),
    group_label_size = na_null(input$venn_label), expand_limits = input$venn_ratio %||% 1.5,
    fill_alpha = input$venn_alpha %||% 0.45))$value, error = function(e) e)
  validate(need(!inherits(res, "error"), if (inherits(res, "error")) paste("Venn:", conditionMessage(res)) else ""))
  res
})

output$qc_grid_ui <- renderUI({
  if (!data_ready())
    return(helpText("Load the expression file and the sample info (or use the demo data): the QC plots appear automatically."))
  dl <- function(id) downloadButton(id, "PNG", class = "btn-xs")
  cell <- function(title, ui, id) div(class = "qc-cell", h5(title), ui, dl(id))
  cq <- function(title, id) cell(title, plotOutput(paste0("cq_", id), height = "300px"), paste0("dl_cq_", id))
  if (count_mode()) return(tagList(
    fluidRow(column(6, cq("Library size", "lib")), column(6, cq("Genes detected per sample", "det"))),
    fluidRow(column(6, cq("Count distribution", "dens")), column(6, cq("Relative log expression (RLE)", "rle"))),
    fluidRow(column(6, cell("PCA", plotOutput("qc_pca", height = "330px"), "dl_qc_pca")), column(6, cq("Sample correlation (log2 CPM)", "cor"))),
    fluidRow(column(6, cq("Mean-variance of the counts", "mv"))),
    tags$details(tags$summary("Library sizes and scaling factors"), tableOutput("nm_table"),
                 downloadButton("dl_nm_table", "CSV", class = "btn-xs")),
    if (!is.null(salmon_res()) && in_mode() == "salmon_zip") {
      sq <- salmon_qc(); has_map <- any(!is.na(sq$MappingRate)); has_fl <- length(attr(sq, "fld")) > 0
      tagList(hr(), h4("Salmon QC"),
        if (has_map || has_fl) fluidRow(if (has_map) column(6, cq("Mapping rate", "smap")), if (has_fl) column(6, cq("Fragment length distribution", "sfld")))
        else helpText("The zip holds only quant.sf files (no aux_info/meta_info.json or libParams/flenDist.txt), so there is no Salmon QC to plot."),
        if (has_map) div(style = "overflow-x:auto;", tableOutput("salmon_qc_tbl")))
    },
    uiOutput("qc_sheet_ui"),
    hr(), fluidRow(column(6, cell("Venn diagram", plotOutput("qc_venn", height = "330px"), "dl_qc_venn"))),
    uiOutput("venn_regions_ui")))
  tagList(
    fluidRow(column(6, cell("Number of genes per sample", imageOutput("qc_bar", height = "auto"), "dl_qc_bar")),
             column(6, cell("Box plot", imageOutput("qc_box", height = "auto"), "dl_qc_box"))),
    fluidRow(column(6, cell("PCA", plotOutput("qc_pca", height = "330px"), "dl_qc_pca")),
             column(6, cell("Venn diagram", plotOutput("qc_venn", height = "330px"), "dl_qc_venn"))),
    uiOutput("venn_regions_ui"))
})

# ---- Genes in the diagram (detected-genes Venn only): every region with its genes ----
venn_vr <- reactive({
  req(data_ready()); g <- input$venn_groups
  validate(need(length(g) >= 2, ""))
  titles <- vapply(seq_along(g), function(i) input[[paste0("vt_", i)]] %||% g[i], character(1))
  md <- qc_group_md()
  venn_regions(detected_sets(venn_matrix(), md, g, (input$venn_thr %||% 70) / 100, titles))
})
output$venn_regions_ui <- renderUI({
  vr <- tryCatch(venn_vr(), error = function(e) NULL); req(vr)
  tagList(hr(), h5("Detected genes in the diagram"),
    helpText("Every gene is listed in exactly one region (the exact combination of groups it was detected in). ",
             "Click a row to see its members, then copy them from the box."),
    fluidRow(column(6, DT::DTOutput("venn_reg_dt")),
             column(6, uiOutput("venn_reg_box"))),
    downloadButton("dl_venn_xlsx", "Excel workbook (3 sheets)", class = "btn-sm"))
})
output$venn_reg_dt <- DT::renderDT({
  vr <- venn_vr()
  DT::datatable(vr$summary[, c("Region", "Count")], rownames = FALSE, selection = "single",
                class = "compact stripe", options = list(pageLength = 15, dom = "tip", ordering = FALSE))
})
output$venn_reg_box <- renderUI({
  vr <- venn_vr(); i <- input$venn_reg_dt_rows_selected
  if (is.null(i)) return(helpText("Select a region on the left."))
  r <- vr$summary$Region[i]; p <- vr$members[[r]]
  tagList(tags$b(sprintf("%s: %d feature(s)", r, length(p))),
          tags$textarea(readonly = NA, rows = 12, style = "width:100%; font-family:monospace;",
                        onclick = "this.select();", paste(p, collapse = "\n")))
})
output$dl_venn_xlsx <- downloadHandler(
  filename = function() "Venn_detected_genes.xlsx",
  content = function(file) venn_workbook(venn_vr(), file))

# count-level QC plots (count inputs)
cnt_plots <- list(
  lib  = function() qc_lib_size(qc_sort(counts_aligned()), grp_vec(), group_colors_all()),
  det  = function() qc_detected_genes(qc_sort(counts_aligned()), grp_vec(), group_colors_all()),
  dens = function() { q <- qc_norm_vals(); plot_norm_density(q$v, grp_vec(), group_colors_all(), q$title, q$xlab) },
  rle  = function() { q <- qc_norm_vals(); plot_rle(q$v, grp_vec(), group_colors_all(), q$title) },
  cor  = function() qc_sample_cor(qc_matrix(), grp_vec()),
  mv   = function() qc_mean_var(qc_sort(counts_aligned())),
  smap = function() { q <- salmon_qc(); qc_salmon_mapping(q[q$Sample %in% common(), ], grp_vec(), group_colors_all()) },
  sfld = function() { q <- salmon_qc(); p <- qc_salmon_fld(q, grp_vec(), group_colors_all(), keep = common()); validate(need(!is.null(p), "No fragment-length files (libParams/flenDist.txt) in the upload.")); p })
for (k in names(cnt_plots)) local({
  kk <- k
  output[[paste0("cq_", kk)]] <- renderPlot({ req(data_ready()); print(cnt_plots[[kk]]()) }, res = 100)
  output[[paste0("dl_cq_", kk)]] <- downloadHandler(paste0("QC_", kk, ".png"),
    function(file) ggplot2::ggsave(file, cnt_plots[[kk]](), width = 8, height = 5, dpi = 300, bg = "white"))
})
# ---- QC columns of the sample sheet (trimming / mapping statistics) ----
qc_sheet_md <- reactive({ md <- sample_meta(); cs <- intersect(common(), rownames(md))
  if (qc_by_group()) cs <- cs[order(match(md[cs, "Group"], group_levels_all()))]
  md[cs, , drop = FALSE] })
output$qc_sheet_ui <- renderUI({
  cc <- tryCatch(qc_sheet_cols(qc_sheet_md()), error = function(e) NULL)
  if (is.null(cc) || (!length(cc$pct) && length(cc$funnel) < 2)) return(NULL)
  tagList(hr(), h4("Sequencing QC (from the sample sheet)"),
    helpText("Percentages from the trimming / mapping steps with a dashed line at 3 MAD from the median (red = candidate for exclusion), ",
             "the read funnel, and the recorded depth against the counted reads. Such columns can also be ticked as known technical covariates in the SVA tab."),
    if (length(cc$pct)) plotOutput("qc_sheet_pct", height = "320px"),
    if (length(cc$funnel) >= 2) plotOutput("qc_sheet_funnel", height = "300px"),
    if (length(cc$funnel)) plotOutput("qc_sheet_depth", height = "320px"),
    uiOutput("qc_sheet_flags_ui"))
})
output$qc_sheet_pct <- renderPlot(qc_sheet_pct(qc_sheet_md(), qc_sheet_cols(qc_sheet_md())$pct, grp_vec(), group_colors_all()), res = 100)
output$qc_sheet_funnel <- renderPlot(qc_sheet_funnel(qc_sheet_md(), qc_sheet_cols(qc_sheet_md())$funnel, grp_vec(), group_colors_all()), res = 100)
output$qc_sheet_depth <- renderPlot({ f <- qc_sheet_cols(qc_sheet_md())$funnel
  qc_sheet_depth(qc_sheet_md(), f[[length(f)]], qc_sort(counts_aligned()), grp_vec(), group_colors_all()) }, res = 100)
output$qc_sheet_flags_ui <- renderUI({
  fl <- qc_sheet_flags(qc_sheet_md(), qc_sheet_cols(qc_sheet_md())$pct)
  if (!nrow(fl)) helpText("No sample is more than 3 MAD from the median in any percentage column.")
  else tagList(h5("Samples beyond 3 MAD (candidates for exclusion in the 'Sample info' tab)"), tableOutput("qc_sheet_flags_tbl"))
})
output$qc_sheet_flags_tbl <- renderTable(qc_sheet_flags(qc_sheet_md(), qc_sheet_cols(qc_sheet_md())$pct), digits = 2)
output$salmon_qc_tbl <- renderTable({ q <- salmon_qc(); q[q$Sample %in% common(), ] }, digits = 2)

output$qc_bar <- renderImage({ list(src = qc_bar_path(), contentType = "image/png", width = "100%") }, deleteFile = FALSE)
output$qc_box <- renderImage({ list(src = qc_box_path(), contentType = "image/png", width = "100%") }, deleteFile = FALSE)
output$qc_pca  <- renderPlot({ print(qc_pca_obj()) }, res = 100)
output$qc_venn <- renderPlot({ print(qc_venn_obj()) }, res = 100)

output$dl_qc_bar  <- downloadHandler("QC_barplot.png", function(file) file.copy(qc_bar_path(), file))
output$dl_qc_box  <- downloadHandler("QC_boxplot.png", function(file) file.copy(qc_box_path(), file))
output$dl_qc_pca  <- downloadHandler("QC_PCA.png", function(file) ggplot2::ggsave(file, qc_pca_obj(), width = 9, height = 7, dpi = 300))
output$dl_qc_venn <- downloadHandler("QC_venn.png", function(file)
  ggplot2::ggsave(file, qc_venn_obj(), width = 8 / sqrt(input$venn_ratio %||% 1.5),
                  height = 7 / sqrt(input$venn_ratio %||% 1.5), dpi = 300, bg = "white"))

# ---- outlier detection: VST -> PCA (top N genes) -> robust Mahalanobis distance; the level only re-flags ----
out_res <- reactiveVal(NULL)
out_key <- reactive(paste(stage_key(qc_matrix()), pca_n(), input$out_k %||% 3))
out_valid <- reactive({ r <- out_res(); if (!is.null(r) && identical(r$key_in, out_key())) r else NULL })
out_a <- reactive({ a <- input$out_alpha; if (is.null(a) || is.na(a) || a <= 0 || a >= 1) 0.025 else a })
output$out_msg <- renderUI({
  if (!requireNamespace("rrcov", quietly = TRUE))
    div(class = "alert alert-danger", style = "padding:6px; font-size:12px;", "The 'rrcov' package is not installed on this server.")
})
observeEvent(input$out_run, {
  req(data_ready())
  withProgress(message = "Detecting outliers...", value = 0.5, {
    r <- tryCatch(if (count_mode()) pca_outliers(counts_aligned(), pca_n(), input$out_k %||% 3, "counts")
                  else pca_outliers(qc_matrix(), pca_n(), input$out_k %||% 3, "log"), error = function(e) e)
  })
  if (inherits(r, "error")) return(showNotification(paste("Outlier detection:", conditionMessage(r)), type = "error", duration = NULL))
  if (r$k < (input$out_k %||% 3)) showNotification(sprintf("Only %d PCs were used (too few samples for %d).", r$k, input$out_k %||% 3), type = "message")
  r$key_in <- out_key(); out_res(r)
})
out_flag <- reactive({ r <- out_valid(); req(r); pca_outliers_flag(r, out_a()) })
output$out_plot <- renderPlot({
  r <- out_valid()
  validate(need(!is.null(r), "Press 'Detect outliers' (uses the data and the top-N setting of the QC plots)."))
  pca_outliers_plot(r, out_a(), grp_vec(), group_colors_all())
}, res = 100)
output$out_scores <- renderPlot({ r <- out_valid(); req(r); pca_outliers_scores_plot(r, out_a(), grp_vec(), group_colors_all()) }, res = 100)
output$out_table <- renderTable({
  r <- out_valid(); req(r)
  d <- pca_outliers_table(r, out_a())
  validate(need(nrow(d) > 0, "No sample is flagged at this level."))
  d
}, digits = 3)
output$out_remove_ui <- renderUI({
  r <- out_valid(); req(r)
  n <- length(out_flag())
  if (n == 0) return(helpText("No outliers at this level."))
  actionButton("out_remove", sprintf("Remove detected outliers (%d)", n), class = "btn-warning")
})
observeEvent(input$out_remove, {
  fl <- out_flag(); req(length(fl))
  excluded(union(excluded(), fl))
  showNotification(sprintf("%d sample(s) removed from the analysis: %s", length(fl), paste(fl, collapse = ", ")), type = "warning")
})

# ---- automatic tab switching on the Data page ----
observeEvent(list(input$expr_file, input$star_files, salmon_res(), input$meta_file, input$load_demo), ignoreInit = TRUE, {
  have_expr <- !is.null(input$expr_file) || !is.null(input$star_files) || !is.null(salmon_res())
  both <- demo_on() || (have_expr && (!is.null(input$meta_file) || !is.null(salmon_res())))
  sel <- if (!both && !is.null(input$meta_file)) "Sample info (with Group)" else "Expression data"
  updateTabsetPanel(session, "data_tabs", selected = sel)
})


# ======================= editable tables (DT) =======================
# edits are kept in *_work together with the key of the file they belong to: a new file / setting
# automatically discards them
expr_work <- reactiveVal(NULL); meta_work <- reactiveVal(NULL)
expr_hdr <- reactiveVal(0); meta_hdr <- reactiveVal(0)
df_key <- function(d) paste(dim(d), paste(names(d), collapse = "|"), sum(nchar(as.matrix(d)), na.rm = TRUE), collapse = "_")

expr_raw <- reactive({
  b <- expr_base(); w <- expr_work()
  if (!is.null(w) && identical(attr(w, "src"), stage_key(b))) w else b
})
meta_raw <- reactive({
  b <- meta_base(); w <- meta_work()
  if (!is.null(w) && identical(attr(w, "src"), df_key(b))) w else b
})

# column headers are edited in place: click a header, type the new name, press Enter (or click away)
header_rename_js <- function(id) sprintf(
  "var cont = $(table.table().container());
   function arm() { cont.find('thead th').attr('contenteditable', 'true').css({cursor: 'text'}); }
   arm(); table.on('draw.dt', arm);
   cont.on('focusin', 'thead th', function() { $(this).data('old', $(this).text().trim()); });
   cont.on('focusout', 'thead th', function() {
     var old = $(this).data('old'), nw = $(this).text().trim();
     if (old === undefined) return;
     if (nw === '') { $(this).text(old); return; }
     if (nw !== old) Shiny.setInputValue('%s_colrename', {col: $(this).index(), name: nw, t: Date.now()}, {priority: 'event'});
   });
   cont.on('keydown', 'thead th', function(e) { if (e.key === 'Enter') { e.preventDefault(); this.blur(); } });", id)

# small up / down arrows beside every column name (not the eye column): they sort the table; clicking the name still renames
sort_icons_js <- function() "
  var hdr = table.table().header();
  function addIcons() {
    $(hdr).find('th').each(function(i) {
      if (i === 0 || $(this).find('.sort-wrap').length) return;
      $(this).append('<span class=\"sort-wrap\" contenteditable=\"false\"><i class=\"fa fa-caret-up sort-ico\" data-d=\"asc\" title=\"Sort ascending\"></i><i class=\"fa fa-caret-down sort-ico\" data-d=\"desc\" title=\"Sort descending\"></i></span>');
    });
    var o = table.order(); $(hdr).find('.sort-ico').removeClass('sort-on');
    if (o.length) $(hdr).find('th').eq(o[0][0]).find('.sort-ico[data-d=\"' + o[0][1] + '\"]').addClass('sort-on');
  }
  addIcons(); table.on('draw.dt', addIcons);
  hdr.addEventListener('click', function(e) {      // capture phase: the DataTables header-click sorting never sees the click
    e.stopImmediatePropagation();
    var ic = $(e.target).closest('.sort-ico'); if (!ic.length) return;
    var col = ic.closest('th').index(), d = ic.data('d'), o = table.order();
    if (o.length && o[0][0] === col && o[0][1] === d) table.order([table.columns().indexes().length - 1, 'asc']).draw(); else table.order([col, d]).draw();
  }, true);
  hdr.addEventListener('keypress', function(e) { e.stopImmediatePropagation(); }, true);
  hdr.addEventListener('mousedown', function(e) { if ($(e.target).closest('.sort-ico').length) e.preventDefault(); }, true);"

# first column = eye icon (click: hide / use the row), then the data. The icons are refreshed in the browser
# (message "excl_icons"), so it also works while a search filter or another page is active.
excl_icon_html <- function(hidden, what)
  ifelse(hidden,
         sprintf('<i class="fa fa-eye-slash excl-ico excl-on" title="Hidden from the analysis - click to use this %s again"></i>', what),
         sprintf('<i class="fa fa-eye excl-ico" title="Click to hide this %s from the analysis"></i>', what))
excl_click_js <- function(id) sprintf("
  var cont = $(table.table().container());
  cont.on('click', 'tbody td:first-child', function() {
    var idx = table.row($(this).closest('tr')).index(); if (idx === undefined) return;
    Shiny.setInputValue('%s_excl', {row: idx + 1, t: Date.now()}, {priority: 'event'});
  });
  function lock() { cont.find('thead th:first-child').attr('contenteditable', 'false').css({cursor: 'default'}); }
  lock(); table.on('draw.dt', lock);", id)
# server-side tables: the clicked gene is sent by NAME (the row index of the page is not the row of the data)
excl_click_name_js <- function(id) sprintf("
  var cont = $(table.table().container());
  cont.on('click', 'tbody td:first-child', function() {
    var d = table.row($(this).closest('tr')).data(); if (!d) return;
    Shiny.setInputValue('%s_excl', {gene: String(d[1]), t: Date.now()}, {priority: 'event'});
  });
  function lock() { cont.find('thead th:first-child').attr('contenteditable', 'false').css({cursor: 'default'}); }
  lock(); table.on('draw.dt', lock);", id)
excl_row_cb <- DT::JS("function(row, data) { $(row).toggleClass('row-excl', String(data[0]).indexOf('excl-on') > -1); }")
send_icons <- function(id, hidden, what)
  session$sendCustomMessage("excl_icons", list(id = id, html = as.list(excl_icon_html(hidden, what))))

expr_df <- function(m) {
  d <- data.frame(excl_icon_html(rownames(m) %in% isolate(excl_gene()), "gene"), rownames(m), m,
                  check.names = FALSE, stringsAsFactors = FALSE)
  names(d)[1:2] <- c(" ", id_label()); d
}

output$expr_dt <- DT::renderDT({
  expr_hdr(); expr_base()
  m <- isolate(expr_raw()); req(m)
  d <- expr_df(m)
  DT::datatable(d, rownames = FALSE, selection = "none", escape = -1,
                editable = list(target = "cell", disable = list(columns = 0)),
                class = "compact stripe nowrap", callback = DT::JS(paste(header_rename_js("expr_dt"), excl_click_name_js("expr_dt"), sep = "\n")),
                options = list(scrollX = TRUE, scrollY = "52vh", pageLength = 50, ordering = FALSE,   # headers are editable, so no sorting
                               lengthMenu = c(25, 50, 100, 500), rowCallback = excl_row_cb)) %>%
    DT::formatRound(columns = seq_len(ncol(d))[-(1:2)], digits = 3)
}, server = TRUE)      # server-side: the browser only gets the visible page, however many genes there are
proxy_expr <- DT::dataTableProxy("expr_dt")

observeEvent(input$expr_dt_excl, {
  nm <- as.character(input$expr_dt_excl$gene); req(length(nm) == 1, !is.na(nm), nm %in% rownames(expr_raw()))
  ex <- excl_gene(); ex <- if (nm %in% ex) setdiff(ex, nm) else union(ex, nm)
  excl_gene_rv(list(src = stage_key(expr_base()), names = ex))
})
observeEvent(input$excl_gene_restore, excl_gene_rv(list(src = stage_key(expr_base()), names = character(0))))
observeEvent(excl_gene(), {     # redraw the current page (search and page are kept) so the icons follow the hidden set
  m <- tryCatch(expr_raw(), error = function(e) NULL); req(m)
  DT::replaceData(proxy_expr, expr_df(m), resetPaging = FALSE, rownames = FALSE)
}, ignoreInit = TRUE)
output$excl_gene_ui <- renderUI({
  n <- length(excl_gene()); req(n > 0)
  div(class = "alert alert-warning", style = "padding:6px; font-size:12px;",
      sprintf("%d gene(s) hidden from the analysis (faded rows). ", n),
      actionButton("excl_gene_restore", "Use all genes again", class = "btn-xs"))
})

observeEvent(input$expr_dt_cell_edit, {
  info <- input$expr_dt_cell_edit; m <- expr_raw()
  for (k in seq_len(nrow(info))) {
    r <- info$row[k]; j <- info$col[k]; v <- trimws(as.character(info$value[k]))     # column 0 is the eye icon
    if (j == 1) {                                             # gene name
      if (!nzchar(v) || v %in% rownames(m)[-r]) showNotification("Names must be non-empty and unique.", type = "warning")
      else {
        old <- rownames(m)[r]; rownames(m)[r] <- v
        if (old %in% excl_gene()) excl_gene_rv(list(src = stage_key(expr_base()), names = c(setdiff(excl_gene(), old), v)))
      }
    } else {
      x <- if (!nzchar(v) || tolower(v) %in% c("na", "nan")) NA_real_ else suppressWarnings(as.numeric(v))
      if (is.na(x) && nzchar(v) && !tolower(v) %in% c("na", "nan")) showNotification("Please enter a number (or leave empty for NA).", type = "warning")
      else m[r, j - 1] <- x
    }
  }
  attr(m, "src") <- stage_key(expr_base()); expr_work(m)
  DT::replaceData(proxy_expr, expr_df(m), resetPaging = FALSE, rownames = FALSE)
})
observeEvent(input$expr_dt_colrename, {
  a <- input$expr_dt_colrename; m <- expr_raw(); j <- a$col; nm <- a$name      # column 0 is the eye icon
  if (j == 0) { }
  else if (j == 1) { id_label(nm) }
  else {
    cn <- colnames(m)
    if (nm %in% cn[-(j - 1)]) return(showNotification("That column name is already used.", type = "warning"))
    cn[j - 1] <- nm; colnames(m) <- cn
    attr(m, "src") <- stage_key(expr_base()); expr_work(m)
  }
  expr_hdr(expr_hdr() + 1)
})

# sample info: same eye icon; the sample names are read from the sample-name column
meta_sample_names <- function(d) {
  sc <- isolate(input$sample_col); if (is.null(sc) || !sc %in% names(d)) sc <- names(d)[1]
  as.character(d[[sc]])
}
meta_df <- function(d) {
  out <- data.frame(excl_icon_html(meta_sample_names(d) %in% isolate(excluded()), "sample"), d,
                    check.names = FALSE, stringsAsFactors = FALSE)
  names(out)[1] <- " "; out$.orig <- seq_len(nrow(out)); out      # hidden last column: the original row order (the sort arrows go back to it)
}
output$meta_dt <- DT::renderDT({
  meta_hdr(); meta_base()
  d <- isolate(meta_raw()); req(d)
  md <- meta_df(d)
  DT::datatable(md, rownames = FALSE, selection = "none", escape = -1,
                editable = list(target = "cell", disable = list(columns = 0)),
                class = "compact stripe nowrap",
                callback = DT::JS(paste(header_rename_js("meta_dt"), excl_click_js("meta_dt"), sort_icons_js(), sep = "\n")),
                options = list(scrollX = TRUE, scrollY = "45vh", pageLength = 50, ordering = TRUE, order = list(list(ncol(md) - 1, "asc")), columnDefs = list(list(visible = FALSE, targets = ncol(md) - 1)), deferRender = TRUE,   # sorting only through the arrows (sort_icons_js)
                               rowCallback = excl_row_cb))
}, server = FALSE)
proxy_meta <- DT::dataTableProxy("meta_dt")

observeEvent(input$meta_dt_excl, {
  nm <- meta_sample_names(meta_raw())[input$meta_dt_excl$row]; req(length(nm) == 1, !is.na(nm))
  if (!nm %in% all_matched())
    return(showNotification("This sample is not matched to a column of the expression data, so it is not used anyway.", type = "message"))
  ex <- excluded(); excluded(if (nm %in% ex) setdiff(ex, nm) else union(ex, nm))
})
observe({                     # also follows the restore button and the outlier removal
  ex <- excluded(); d <- isolate(tryCatch(meta_raw(), error = function(e) NULL)); req(d)
  send_icons("meta_dt", meta_sample_names(d) %in% ex, "sample")
})

observeEvent(input$meta_dt_cell_edit, {
  info <- input$meta_dt_cell_edit; d <- meta_raw()               # column 0 is the eye icon
  for (k in seq_len(nrow(info)))
    d[info$row[k], info$col[k]] <- DT::coerceValue(info$value[k], d[info$row[k], info$col[k]])
  attr(d, "src") <- df_key(meta_base()); meta_work(d)
  DT::replaceData(proxy_meta, meta_df(d), resetPaging = FALSE, rownames = FALSE)
})
observeEvent(input$meta_dt_colrename, {
  a <- input$meta_dt_colrename; d <- meta_raw(); j <- a$col; nm <- a$name      # column 0 is the eye icon
  if (j == 0) return(meta_hdr(meta_hdr() + 1))
  if (nm %in% names(d)[-j]) return(showNotification("That column name is already used.", type = "warning"))
  names(d)[j] <- nm
  attr(d, "src") <- df_key(meta_base()); meta_work(d); meta_hdr(meta_hdr() + 1)
})

# ---- the sample sheet can be built in the app: add / remove / move columns (an uploaded file replaces the table) ----
output$meta_tools_ui <- renderUI({
  d <- tryCatch(meta_raw(), error = function(e) NULL); req(d)
  cn <- names(d); sc <- isolate(input$sample_col)
  tagList(
    if (ncol(d) < 2) div(class = "alert alert-info", style = "padding:6px;",
      "The table starts with the sample names of the expression file. Add a column (e.g. Group), then double-click its cells to fill them in."),
    div(style = "display:flex; gap:6px; align-items:flex-start; flex-wrap:wrap; margin:6px 0;",
        actionButton("meta_add", "Add column", icon = icon("plus"), class = "btn-sm btn-default"),
        div(style = "width:190px; margin-bottom:-15px;", selectInput("meta_colsel", NULL, setdiff(cn, sc), width = "100%")),
        actionButton("meta_left", NULL, icon = icon("arrow-left"), class = "btn-sm btn-default", title = "Move the selected column to the left"),
        actionButton("meta_right", NULL, icon = icon("arrow-right"), class = "btn-sm btn-default", title = "Move the selected column to the right"),
        actionButton("meta_del", NULL, icon = icon("trash"), class = "btn-sm btn-default", title = "Remove the selected column")))
})
set_meta <- function(d) { attr(d, "src") <- df_key(meta_base()); meta_work(d); meta_hdr(meta_hdr() + 1) }
observeEvent(input$meta_add, {
  d <- meta_raw(); nm <- "New column"; k <- 1
  while (nm %in% names(d)) { k <- k + 1; nm <- paste("New column", k) }
  d[[nm]] <- rep("", nrow(d)); set_meta(d)
  updateSelectInput(session, "meta_colsel", selected = nm)
})
observeEvent(input$meta_del, {
  d <- meta_raw(); cn <- input$meta_colsel; req(cn %in% names(d))
  d[[cn]] <- NULL; set_meta(d)
})
move_meta_col <- function(dir) {
  d <- meta_raw(); cn <- input$meta_colsel; req(cn %in% names(d))
  i <- match(cn, names(d)); j <- i + dir; req(j >= 1, j <= ncol(d))
  ord <- seq_len(ncol(d)); ord[c(i, j)] <- ord[c(j, i)]
  d <- d[, ord, drop = FALSE]; set_meta(d)
}
observeEvent(input$meta_left, move_meta_col(-1))
observeEvent(input$meta_right, move_meta_col(1))

output$group_order_ui <- renderUI({
  md <- sample_meta()[common(), , drop = FALSE]
  lv <- group_levels_all(); n <- length(lv)
  btn <- function(i, act, label, disabled) tags$button(type = "button", class = "btn btn-xs btn-default", disabled = if (disabled) NA else NULL,
                                                      onclick = sprintf("groupAct(%d,'%s')", i, act), label)
  rows <- lapply(seq_len(n), function(i) tags$tr(
    tags$td(lv[i]), tags$td(sum(md$Group == lv[i])),
    tags$td(btn(i, "up", HTML("&#9650;"), i == 1), btn(i, "down", HTML("&#9660;"), i == n))))
  tagList(helpText("Move a group up or down: the samples of the plots (QC, normalization, heatmap ...) are shown group by group in this order."),
          tags$table(class = "table table-condensed", style = "width:auto;",
                     tags$thead(tags$tr(tags$th("Group"), tags$th("Samples"), tags$th(""))), tags$tbody(rows)))
})
observeEvent(input$g_action, {
  a <- input$g_action; lv <- group_levels_all(); n <- length(lv); i <- a$i
  if (is.null(i) || i < 1 || i > n) return()
  idx <- seq_len(n)
  if (a$a == "up" && i > 1) idx[c(i - 1, i)] <- idx[c(i, i - 1)]
  if (a$a == "down" && i < n) idx[c(i, i + 1)] <- idx[c(i + 1, i)]
  group_order_rv(lv[idx])
})
