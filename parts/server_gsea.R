# ======================= GSEA (fgsea, clusterProfiler) =======================
gsea_all <- reactiveVal(NULL)    # list: method -> ontology -> contrast -> table (the common GSEA table)
gsea_dir <- reactiveVal(NULL)
gsea_stats <- reactiveVal(NULL)  # contrast -> ranking used (ids as in the gene sets), for the running-score plot
gsea_run <- reactiveVal(NULL)    # list(orgdb, idt) of the last run

gsea_missing <- reactive({
  need <- c("fgsea", "data.table", "GO.db", "AnnotationDbi", "callr", input$ora_org)
  if ("clusterProfiler" %in% input$gsea_methods) need <- c(need, "clusterProfiler")
  need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
})

output$gsea_contrasts_ui <- renderUI({
  validate(need(!is.null(de_res()), "Run the differential analysis first (tab 4)."))
  cn <- de_res()$single_names
  tagList(
    if (length(gsea_missing()))
      div(class = "alert alert-warning", "Missing R packages: ", strong(paste(gsea_missing(), collapse = ", "))),
    checkboxGroupInput("gsea_contrasts", "Contrasts", choices = cn, selected = cn))
})

observeEvent(input$run_gsea, {
  if (is.null(de_res())) return(showNotification("Run the differential analysis first.", type = "error"))
  if (length(gsea_missing()))
    return(showNotification(paste("Missing packages:", paste(gsea_missing(), collapse = ", ")), type = "error"))
  if (!length(input$gsea_contrasts) || !length(input$gsea_ont) || !length(input$gsea_methods))
    return(showNotification("Choose at least one contrast, one ontology and one method.", type = "error"))
  nn <- function(x) if (is.null(x) || is.na(x)) NULL else x
  nn_or <- function(x, default) if (is.null(x) || is.na(x)) default else x    # blank = no limit
  r <- de_res(); idt <- ora_id_type()
  # ranking = the test statistic: limma -> moderated t (a treat fit has none, so the contrasts fit is re-moderated with eBayes);
  # edgeR / DESeq2 -> the statistic stored in the result (signed sqrt(F) / Wald)
  fit <- NULL
  if (!is.null(r$cfit)) {
    fe <- if (r$test == "eBayes") r$fit else
      limma::eBayes(r$cfit, trend = isTRUE(input$de_trend), robust = isTRUE(input$de_robust))
    rk <- lapply(setNames(input$gsea_contrasts, input$gsea_contrasts), function(cf) {
      tt <- limma::topTable(fe, coef = cf, number = Inf, sort.by = "none"); setNames(tt$t, rownames(tt)) })
  } else rk <- r$rank_stats[input$gsea_contrasts]
  stats_list <- lapply(rk, function(v) { names(v) <- strip_ids(names(v), idt); v })
  out <- file.path(session_tmp, paste0("GSEA_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  orgdb <- input$ora_org; run_info <- list(orgdb = orgdb, idt = id_keytype(idt))
  start_job("GSEA", "run_fgsea_app",
    list(fit = fit, orgdb = orgdb, onts = input$gsea_ont, coefs = input$gsea_contrasts,
         stats_list = stats_list, id_type = id_keytype(idt), methods = input$gsea_methods,
         min_size = nn_or(input$gsea_min, 1), max_size = nn_or(input$gsea_max, 1e6), nperm = nn_or(input$gsea_nperm, 10000),
         padj_filter = nn(input$gsea_padj), seed = SEED, save_dir = out),
    on_done = function(res) {
      gsea_all(res); gsea_dir(out); gsea_stats(stats_list); gsea_run(run_info)
      if (dir.exists(out)) addResourcePath(paste0("gseares_", session$token), out)
      updateTabsetPanel(session, "gsea_tabs", selected = "Result files")
    })
})

# ---- filters and simplification: one bar above the tabs, valid for every table, plot and method ----
output$gsea_bar <- renderUI({
  all <- gsea_all(); if (is.null(all)) return(NULL)
  ms <- names(all)
  wellPanel(style = "padding:8px;",
    fluidRow(
      column(3, selectInput("gsea_method", "Method", setNames(ms, vapply(ms, gsea_method_label, "")))),
      column(2, numericInput("gsea_f_padj", "padj <=", 0.05, min = 0, max = 1, step = 0.01)),
      column(2, numericInput("gsea_f_pval", "pval <=", NA, min = 0, max = 1, step = 0.01)),
      column(3, selectInput("gsea_f_dir", "Direction", c("Both" = "both", "Activated (NES > 0)" = "up", "Suppressed (NES < 0)" = "down"))),
      column(2, numericInput("gsea_f_nes", "|NES| >=", 0, min = 0, step = 0.1))),
    fluidRow(
      column(2, numericInput("gsea_f_smin", "Set size >=", NA, min = 1)),
      column(2, numericInput("gsea_f_smax", "Set size <=", NA, min = 1)),
      column(2, numericInput("gsea_f_le", "Leading edge >=", NA, min = 1)),
      column(3, textInput("gsea_f_kw", "Name contains (text / regex)", "")),
      column(3, numericInput("gsea_f_top", "Top N per table (blank = all)", NA, min = 1))),
    fluidRow(
      column(3, checkboxInput("gsea_simp", "Remove redundant terms", FALSE)),
      column(5, conditionalPanel("input.gsea_simp",
        selectInput("gsea_simp_engine", "Similarity",
                    c("Jaccard: overlap of the leading-edge genes" = "jaccard",
                      "rrvgo: GO semantic similarity" = "rrvgo",
                      "simplify rule: GO semantic similarity (as clusterProfiler::simplify)" = "simplify")))),
      column(4, conditionalPanel("input.gsea_simp", numericInput("gsea_simp_cut", "Similarity cut-off", 0.7, min = 0.05, max = 1, step = 0.05)))))
})

gsea_fargs <- debounce(reactive(list(
  padj = input$gsea_f_padj, pval = input$gsea_f_pval, dir = input$gsea_f_dir %||% "both", nes = input$gsea_f_nes %||% 0,
  smin = input$gsea_f_smin, smax = input$gsea_f_smax, le = input$gsea_f_le, kw = input$gsea_f_kw %||% "", top = input$gsea_f_top,
  simp = isTRUE(input$gsea_simp), engine = input$gsea_simp_engine %||% "jaccard", cut = input$gsea_simp_cut %||% 0.7,
  method = input$gsea_method)), 700)

# the tables the plots use: chosen method -> filtered (-> simplified) -> top N; same shape as one method of gsea_all()
gsea_res <- reactive({
  all <- gsea_all(); req(all); a <- gsea_fargs()
  m <- if (!is.null(a$method) && a$method %in% names(all)) a$method else names(all)[1]
  info <- gsea_run()
  if (a$simp && a$engine != "jaccard") {
    miss <- c("rrvgo", info$orgdb)[!vapply(c("rrvgo", info$orgdb), requireNamespace, logical(1), quietly = TRUE)]
    if (length(miss)) { showNotification(paste("Simplification needs the package(s):", paste(miss, collapse = ", ")), type = "error", id = "gsea_simp_miss"); a$simp <- FALSE }
  }
  onts <- names(all[[m]])
  lapply(setNames(onts, onts), function(o) lapply(all[[m]][[o]], function(d) {
    d <- gsea_filter(d, a$padj, a$pval, a$dir, a$nes, a$smin, a$smax, a$le, a$kw)
    if (a$simp && nrow(d) > 1) {
      d <- tryCatch(gsea_simplify(d, a$engine, a$cut, ont = o, orgdb = info$orgdb),
                    error = function(e) { showNotification(paste("Simplification failed:", conditionMessage(e)), type = "warning", id = "gsea_simp_err"); d })
      if ("kept" %in% names(d)) d <- d[d$kept, , drop = FALSE]
    }
    gsea_filter(d, top_n = a$top)
  }))
})

gsea_res_url <- function(rel) {
  comps <- strsplit(rel, "/", fixed = TRUE)[[1]]
  paste0("gseares_", session$token, "/", paste(vapply(comps, utils::URLencode, "", reserved = TRUE), collapse = "/"))
}

# result files as written by the run (all terms kept by "Keep padj <="): method | ontology | file | terms | download
output$gsea_files_ui <- renderUI({
  validate(need(!is.null(gsea_all()) && !is.null(gsea_dir()), "No GSEA results yet."))
  d <- gsea_dir()
  files <- list.files(d, pattern = "\\.csv$", recursive = TRUE)
  validate(need(length(files) > 0, "No result files were written."))
  trs <- lapply(files, function(f) {
    df <- safe_csv(file.path(d, f))
    total <- if (is.null(df)) 0L else nrow(df)
    n <- if (is.null(df) || !"padj" %in% colnames(df)) 0L else sum(df$padj < 0.05, na.rm = TRUE)
    parts <- strsplit(f, "/", fixed = TRUE)[[1]]
    tags$tr(tags$td(sub("_(fgsea|clusterProfiler)\\.csv$", "", basename(f))), tags$td(gsea_method_label(parts[1])),
            tags$td(sub("^GO_", "GO:", parts[2])), tags$td(basename(f)), tags$td(total), tags$td(n),
            tags$td(tags$a(icon("download"), href = gsea_res_url(f), download = basename(f),
                           class = "btn btn-xs btn-default", title = "Download this CSV")))
  })
  tags$table(class = "table table-condensed table-hover",
    tags$thead(tags$tr(tags$th("Gene set (contrast)"), tags$th("Method"), tags$th("Ontology"),
                       tags$th("Files"), tags$th("Total terms"), tags$th("Terms (padj < 0.05)"), tags$th(""))),
    tags$tbody(trs))
})

output$dl_gsea_csvs <- downloadHandler("GSEA_all_CSVs.zip", function(file) {
  d <- gsea_dir(); req(d, dir.exists(d))
  f <- list.files(d, pattern = "\\.csv$", recursive = TRUE); req(length(f) > 0)
  zip::zip(file, files = f, root = d)
})

# ---- contrast / ontology pickers shared by the plots ----
gsea_pick_ui <- function(prefix) {
  r <- gsea_res(); validate(need(!is.null(r), "No GSEA results yet."))
  cn <- unique(unlist(lapply(r, names)))
  fluidRow(column(3, selectInput(paste0(prefix, "_ont"), "Ontology", setNames(names(r), paste0("GO:", names(r))))),
           column(5, selectInput(paste0(prefix, "_cn"), "Contrast", cn)))
}
gsea_get <- function(prefix) {
  r <- gsea_res(); req(r, input[[paste0(prefix, "_ont")]], input[[paste0(prefix, "_cn")]])
  d <- r[[input[[paste0(prefix, "_ont")]]]][[input[[paste0(prefix, "_cn")]]]]
  validate(need(!is.null(d) && nrow(d) > 0, "No pathways for this selection (check the filters above)."))
  d <- as.data.frame(d); d$le_size <- gsea_le_size(d$leadingEdge); d$leadingEdge <- vapply(d$leadingEdge, paste, "", collapse = ";")
  d
}
# height from the wrapped label lines: every pathway row is as tall as its longest label
lines_of <- function(x, width = 50) lengths(strsplit(stringr::str_wrap(as.character(x), width), "\n"))
gsea_plot_h <- function(pathways, extra = 170) {
  if (!length(pathways)) return(400)
  min(9000, max(380, (19 * max(lines_of(pathways)) + 10) * length(pathways) + extra))
}

# ---- NES bar plot: top pathways of one contrast, up / down / both, any metric on the axis ----
GSEA_FILL <- c("-log10(padj)" = "padj", "NES" = "NES", "Gene-set size" = "size", "Leading-edge size" = "le")
output$gsea_nes_ctl <- renderUI(tagList(
  gsea_pick_ui("gn"),
  fluidRow(
    column(3, numericInput("gn_top", "Pathways per direction", 10, min = 1)),
    column(3, radioButtons("gn_dir", "Show", c("Both" = "both", "Only up (NES > 0)" = "up", "Only down (NES < 0)" = "down"), inline = FALSE)),
    column(3, selectInput("gn_x", "Axis (bar length)", GSEA_METRICS)),
    column(3, selectInput("gn_fill", "Colour", GSEA_FILL)))))
gsea_nes_obj <- reactive({
  d <- gsea_get("gn"); k <- input$gn_top %||% 10
  d <- gsea_nes_data(d, input$gn_dir %||% "both", k)
  validate(need(nrow(d) > 0, "No pathways in this direction at the current filters."))
  xk <- input$gn_x %||% "NES"; fk <- input$gn_fill %||% "padj"
  d$xval <- gsea_metric(d, xk)
  d$fillv <- switch(fk, padj = -log10(pmax(d$padj, 1e-300)), NES = d$NES, size = d$size, le = d$le_size)
  d$pathway <- factor(d$pathway, levels = d$pathway[order(d$xval)])
  sc <- if (identical(fk, "NES")) scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "NES")
        else scale_fill_gradient(low = "grey80", high = "red", name = names(GSEA_FILL)[match(fk, GSEA_FILL)])
  ggplot(d, aes(xval, pathway, fill = fillv)) + geom_col() + sc +
    scale_y_discrete(labels = function(x) stringr::str_wrap(x, 50)) +
    geom_vline(xintercept = 0) + labs(x = gsea_metric_label(xk), y = NULL, title = paste("GSEA:", input$gn_cn)) + theme_bw(base_size = 13)
})
gsea_nes_h <- function() { d <- tryCatch(gsea_nes_obj()$data, error = function(e) NULL); if (is.null(d)) 400 else gsea_plot_h(d$pathway) }
output$gsea_nes_plot <- renderPlot(gsea_nes_obj(), res = 100, height = function() gsea_nes_h())
output$dl_gsea_nes <- downloadHandler(
  filename = function() paste0("GSEA_NES_", gsub("[^A-Za-z0-9]+", "_", input$gn_cn %||% "contrast"), "_GO_", input$gn_ont %||% "", ".png"),
  content = function(file) ggplot2::ggsave(file, gsea_nes_obj(), width = 9, height = gsea_nes_h() / 100, dpi = 300, limitsize = FALSE))

# ---- grouped dot plot: x = contrast / ontology / direction / numerator / denominator, optional facets ----
GSEA_DOT_VARS <- c("Contrast" = "contrast", "Ontology" = "ontology", "Direction (sign of the NES)" = "direction",
                   "Group 1 of 'group 1 vs group 2'" = "numerator", "Group 2 of 'group 1 vs group 2'" = "denominator")
output$gsea_cmp_ctl <- renderUI({
  r <- gsea_res(); validate(need(!is.null(r), "No GSEA results yet."))
  cn <- unique(unlist(lapply(r, names)))
  tagList(
    fluidRow(
      column(4, checkboxGroupInput("gc_ont", "Ontologies", setNames(names(r), paste0("GO:", names(r))), selected = names(r), inline = TRUE)),
      column(8, checkboxGroupInput("gc_cn", "Contrasts", cn, selected = cn, inline = TRUE))),
    fluidRow(
      column(3, selectInput("gc_x", "x axis", GSEA_DOT_VARS)),
      column(3, selectInput("gc_facet", "Split into panels by", c("None" = "none", GSEA_DOT_VARS))),
      column(2, selectInput("gc_fdir", "Panels in", c("Columns" = "cols", "Rows" = "rows"))),
      column(2, numericInput("gc_top", "Top pathways per cell", 5, min = 1)),
      column(2, selectInput("gc_col", "Colour", c("NES" = "NES", "-log10(padj)" = "padj")))),
    fluidRow(column(3, selectInput("gc_size", "Dot size", c("-log10(padj)" = "padj", "Gene-set size" = "size", "Leading-edge size" = "le")))))
})
gsea_cmp_obj <- reactive({
  r <- gsea_res(); req(r, input$gc_x, input$gc_ont, input$gc_cn)
  d <- gsea_dot_data(r, input$gc_ont, input$gc_cn)
  validate(need(!is.null(d), "No pathways at the current filters."))
  xv <- input$gc_x; fv <- input$gc_facet %||% "none"
  validate(need(!all(is.na(d[[xv]])), "The contrast names cannot be split into 'group 1 vs group 2': use another x axis."))
  if (!fv %in% c("none", xv) && all(is.na(d[[fv]]))) fv <- "none"
  d <- gsea_dot_select(d, xv, fv, input$gc_top %||% 5)
  d[[xv]] <- factor(d[[xv]], levels = unique(d[[xv]]))
  d$colv <- if (identical(input$gc_col, "padj")) -log10(pmax(d$padj, 1e-300)) else d$NES
  d$sizev <- switch(input$gc_size %||% "padj", padj = -log10(pmax(d$padj, 1e-300)), size = d$size, le = d$le_size)
  ord <- tapply(d$NES, d$pathway, mean); d$pathway <- factor(d$pathway, levels = names(sort(ord)))
  p <- ggplot(d, aes(.data[[xv]], pathway, colour = colv, size = sizev)) + geom_point() +
    (if (identical(input$gc_col, "padj")) scale_colour_gradient(low = "grey80", high = "red", name = "-log10(padj)")
     else scale_colour_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "NES")) +
    scale_size_continuous(name = names(c("-log10(padj)" = "padj", "Gene-set size" = "size", "Leading-edge size" = "le"))[match(input$gc_size %||% "padj", c("padj", "size", "le"))]) +
    scale_y_discrete(labels = function(x) stringr::str_wrap(x, 50)) +
    labs(x = NULL, y = NULL) + theme_bw(base_size = 13) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  if (!fv %in% c("none", xv)) {
    p <- if (identical(input$gc_fdir, "rows")) p + facet_grid(rows = vars(.data[[fv]]), scales = "free_y", space = "free_y")
         else p + facet_grid(cols = vars(.data[[fv]]), scales = "free_x", space = "free_x")
  }
  p
})
gsea_cmp_h <- function() tryCatch({
  p <- gsea_cmp_obj(); d <- p$data; fv <- input$gc_facet %||% "none"
  n <- if (identical(input$gc_fdir, "rows") && !fv %in% c("none", input$gc_x)) nrow(unique(d[, c("pathway", fv)])) else length(unique(d$pathway))
  min(9000, max(380, (19 * max(lines_of(d$pathway)) + 10) * n + 170))
}, error = function(e) 400)
output$gsea_cmp_plot <- renderPlot(gsea_cmp_obj(), res = 100, height = function() gsea_cmp_h())
output$dl_gsea_cmp <- downloadHandler(
  filename = function() "GSEA_dot_plot.png",
  content = function(file) ggplot2::ggsave(file, gsea_cmp_obj(), width = 11, height = gsea_cmp_h() / 100, dpi = 300, limitsize = FALSE))

# ---- Manhattan plot: pathways along the x axis (block per ontology), significance on y ----
output$gsea_man_ctl <- renderUI({
  r <- gsea_res(); validate(need(!is.null(r), "No GSEA results yet."))
  cn <- unique(unlist(lapply(r, names)))
  fluidRow(column(4, selectInput("gm_cn", "Contrast", cn)),
           column(3, checkboxGroupInput("gm_ont", "Ontologies", setNames(names(r), paste0("GO:", names(r))), selected = names(r), inline = TRUE)),
           column(2, selectInput("gm_y", "y axis", c("-log10(padj)" = "padj", "-log10(pval)" = "pval"))),
           column(3, numericInput("gm_lab", "Label the top N", 10, min = 0)))
})
gsea_man_obj <- reactive({
  r <- gsea_res(); req(r, input$gm_cn, input$gm_ont)
  yk <- input$gm_y %||% "padj"; d <- gsea_manhattan_data(r, input$gm_cn, input$gm_ont, yk)
  validate(need(!is.null(d) && nrow(d) > 0, "No pathways at the current filters."))
  d$dir <- ifelse(d$NES > 0, "Activated", "Suppressed")
  ctr <- tapply(d$x, d$ontology, mean)
  lab <- utils::head(d[order(-d$y), , drop = FALSE], input$gm_lab %||% 10)
  ggplot(d, aes(x, y, colour = ontology, shape = dir)) + geom_point(size = 2, alpha = 0.8) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey40") +
    (if (nrow(lab)) ggrepel::geom_text_repel(data = lab, aes(label = stringr::str_wrap(pathway, 35)), size = 3, show.legend = FALSE,
                                             max.overlaps = Inf, box.padding = 0.4))  +
    scale_x_continuous(breaks = ctr, labels = names(ctr)) +
    scale_shape_manual(values = c(Activated = 17, Suppressed = 16), name = NULL) +
    labs(x = NULL, y = paste0("-log10(", yk, ")"), colour = NULL, title = paste("GSEA:", input$gm_cn)) + theme_bw(base_size = 13) +
    theme(panel.grid.minor = element_blank())
})
output$gsea_man_plot <- renderPlot(gsea_man_obj(), res = 100)
output$dl_gsea_man <- downloadHandler(
  filename = function() paste0("GSEA_Manhattan_", gsub("[^A-Za-z0-9]+", "_", input$gm_cn %||% "contrast"), ".png"),
  content = function(file) ggplot2::ggsave(file, gsea_man_obj(), width = 11, height = 6, dpi = 300))

# ---- running score: enrichment curve, hits and ranked statistic of up to 5 pathways (GO sets are read from the OrgDb) ----
output$gsea_rs_ctl <- renderUI(tagList(gsea_pick_ui("gr"), uiOutput("gr_paths_ui")))
output$gr_paths_ui <- renderUI({
  d <- gsea_get("gr"); d <- d[order(d$padj, d$pval), , drop = FALSE]
  selectizeInput("gr_paths", "Pathways (up to 5)", d$pathway, selected = utils::head(d$pathway, 3), multiple = TRUE,
                 options = list(maxItems = 5), width = "100%")
})
gsea_rs_obj <- reactive({
  info <- gsea_run(); st <- gsea_stats()[[input$gr_cn]]
  req(info, st, length(input$gr_paths) > 0)
  d <- gsea_get("gr"); d <- d[match(input$gr_paths, d$pathway), , drop = FALSE]; d <- d[!is.na(d$pathway), , drop = FALSE]
  validate(need(nrow(d) > 0 && !all(is.na(d$go_id)), "The running score needs GO terms with ids."))
  sets <- go_set_genes(info$orgdb, d$go_id, info$idt)
  st <- sort(st, decreasing = TRUE)
  pn <- c("Running enrichment score", "Gene-set hits", "Ranked statistic")
  cv <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
    s <- gsea_running_score(st, sets[[d$go_id[i]]])
    s$label <- sprintf("%s (NES %.2f, padj %.2g)", stringr::str_trunc(d$pathway[i], 60), d$NES[i], d$padj[i]); s$i <- i; s }))
  lv <- unique(cv$label); cv$label <- factor(cv$label, levels = lv)
  tk <- cv[cv$hit, ]; tk$ymin <- tk$i - 1; tk$ymax <- tk$i
  cv$panel <- factor(pn[1], levels = pn); tk$panel <- factor(pn[2], levels = pn)
  mt <- data.frame(rank = seq_along(st), stat = unname(st), panel = factor(pn[3], levels = pn))
  ggplot() +
    geom_hline(data = data.frame(panel = factor(pn[1], levels = pn)), aes(yintercept = 0), colour = "grey70") +
    geom_line(data = cv, aes(rank, ES, colour = label), linewidth = 0.8) +
    geom_segment(data = tk, aes(rank, ymin, xend = rank, yend = ymax, colour = label), show.legend = FALSE) +
    geom_area(data = mt, aes(rank, stat), fill = "grey60") +
    facet_grid(panel ~ ., scales = "free_y") +
    labs(x = "Rank in the ordered gene list", y = NULL, colour = NULL, title = paste("GSEA:", input$gr_cn)) +
    theme_bw(base_size = 13) + theme(legend.position = "bottom", legend.direction = "vertical")
})
output$gsea_rs_plot <- renderPlot(gsea_rs_obj(), res = 100)
output$dl_gsea_rs <- downloadHandler(
  filename = function() paste0("GSEA_running_score_", gsub("[^A-Za-z0-9]+", "_", input$gr_cn %||% "contrast"), ".png"),
  content = function(file) ggplot2::ggsave(file, gsea_rs_obj(), width = 9, height = 7, dpi = 300))
