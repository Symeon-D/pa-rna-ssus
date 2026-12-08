# ======================= GSEA (fgsea, clusterProfiler) =======================
gsea_all <- reactiveVal(NULL)    # list: method -> ontology -> contrast -> table (the common GSEA table)
gsea_dir <- reactiveVal(NULL)
gsea_stats <- reactiveVal(NULL)  # contrast -> ranking used (ids as in the gene sets), for the running-score plot
gsea_run <- reactiveVal(NULL)    # list(orgdb, idt) of the last run

gsea_missing <- reactive({
  need <- c("fgsea", "data.table", "GO.db", "AnnotationDbi", "callr", input$ora_org)
  if ("clusterProfiler" %in% input$gsea_methods) need <- c(need, "clusterProfiler")
  if (any(input$gsea_ont %in% names(MSIGDB_SOURCES))) need <- c(need, "msigdbr")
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

# ranking statistic of each contrast: limma -> moderated t (a treat fit has none, so the contrasts fit is re-moderated with eBayes);
# edgeR / DESeq2 -> the statistic stored in the result (signed sqrt(F) / Wald). Named numeric vectors (gene -> statistic).
# Also used by the Flame module.
gsea_rankings <- function(cns) {
  r <- de_res(); req(r)
  if (!is.null(r$cfit)) {
    fe <- if (r$test == "eBayes") r$fit else
      limma::eBayes(r$cfit, trend = isTRUE(input$de_trend), robust = isTRUE(input$de_robust))
    lapply(setNames(cns, cns), function(cf) {
      tt <- limma::topTable(fe, coef = cf, number = Inf, sort.by = "none"); setNames(tt$t, rownames(tt)) })
  } else r$rank_stats[cns]
}

observeEvent(input$run_gsea, {
  if (is.null(de_res())) return(showNotification("Run the differential analysis first.", type = "error"))
  if (length(gsea_missing()))
    return(showNotification(paste("Missing packages:", paste(gsea_missing(), collapse = ", ")), type = "error"))
  if (!length(input$gsea_contrasts) || !length(input$gsea_ont) || !length(input$gsea_methods))
    return(showNotification("Choose at least one contrast, one ontology and one method.", type = "error"))
  nn <- function(x) if (is.null(x) || is.na(x)) NULL else x
  nn_or <- function(x, default) if (is.null(x) || is.na(x)) default else x    # blank = no limit
  gmt <- if (!is.null(input$gsea_gmt)) input$gsea_gmt$datapath else NULL
  if ("CUSTOM" %in% input$gsea_ont && is.null(gmt)) return(showNotification("Upload a GMT file for 'Your own gene sets'.", type = "error"))
  idt <- ora_id_type()
  fit <- NULL
  stats_list <- lapply(gsea_rankings(input$gsea_contrasts), function(v) { names(v) <- strip_ids(names(v), idt); v })
  out <- file.path(session_tmp, paste0("GSEA_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  orgdb <- input$ora_org; run_info <- list(orgdb = orgdb, idt = id_keytype(idt), gmt = gmt)
  start_job("GSEA", "run_fgsea_app",
    list(fit = fit, orgdb = orgdb, onts = input$gsea_ont, coefs = input$gsea_contrasts,
         stats_list = stats_list, id_type = id_keytype(idt), methods = input$gsea_methods,
         min_size = nn_or(input$gsea_min, 1), max_size = nn_or(input$gsea_max, 1e6), nperm = nn_or(input$gsea_nperm, 10000),
         padj_filter = nn(input$gsea_padj), seed = SEED, save_dir = out, gmt = gmt),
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
      column(2, numericInput("gsea_f_padj", "q-value (padj) smaller than", 0.05, min = 0, max = 1, step = 0.01)),
      column(2, numericInput("gsea_f_pval", "p-value smaller than", NA, min = 0, max = 1, step = 0.01)),
      column(3, selectInput("gsea_f_dir", "Direction", c("Both" = "both", "Activated (NES > 0)" = "up", "Suppressed (NES < 0)" = "down"))),
      column(2, numericInput("gsea_f_nes", "|NES| bigger than", 0, min = 0, step = 0.1))),
    fluidRow(
      column(2, numericInput("gsea_f_smin", "Gene-set size bigger than", NA, min = 1)),
      column(2, numericInput("gsea_f_smax", "Gene-set size smaller than", NA, min = 1)),
      column(2, numericInput("gsea_f_le", "Intersecting genes bigger than", NA, min = 1)),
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
# attribute "counts": data.frame(ontology, contrast, filtered, final) = terms after the filters and after the redundancy removal / top N
gsea_res <- reactive({
  all <- gsea_all(); req(all); a <- gsea_fargs()
  m <- if (!is.null(a$method) && a$method %in% names(all)) a$method else names(all)[1]
  info <- gsea_run()
  if (a$simp && a$engine != "jaccard") {
    miss <- c("rrvgo", info$orgdb)[!vapply(c("rrvgo", info$orgdb), requireNamespace, logical(1), quietly = TRUE)]
    if (length(miss)) { showNotification(paste("Simplification needs the package(s):", paste(miss, collapse = ", ")), type = "error", id = "gsea_simp_miss"); a$simp <- FALSE }
  }
  onts <- names(all[[m]]); cnt <- list()
  out <- lapply(setNames(onts, onts), function(o) {
    cns <- names(all[[m]][[o]])
    setNames(lapply(cns, function(cn) {
      d <- gsea_filter(all[[m]][[o]][[cn]], a$padj, a$pval, a$dir, a$nes, a$smin, a$smax, a$le, a$kw)
      n1 <- nrow(d)
      if (a$simp && nrow(d) > 1) {
        d <- tryCatch(gsea_simplify(d, if (o %in% GSEA_GO_CODES) a$engine else "jaccard", a$cut, ont = o, orgdb = info$orgdb),
                      error = function(e) { showNotification(paste("Simplification failed:", conditionMessage(e)), type = "warning", id = "gsea_simp_err"); d })
        if ("kept" %in% names(d)) d <- d[d$kept, , drop = FALSE]
      }
      d <- gsea_filter(d, top_n = a$top)
      cnt[[length(cnt) + 1]] <<- data.frame(ontology = o, contrast = cn, filtered = n1, final = nrow(d), stringsAsFactors = FALSE)
      d
    }), cns)
  })
  attr(out, "counts") <- do.call(rbind, cnt); attr(out, "simplified") <- a$simp; attr(out, "method") <- m
  out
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
  res_now <- gsea_res(); cnts <- attr(res_now, "counts")
  trs <- lapply(files, function(f) {
    df <- safe_csv(file.path(d, f))
    total <- if (is.null(df)) 0L else nrow(df)
    n <- if (is.null(df) || !"padj" %in% colnames(df)) 0L else sum(df$padj < 0.05, na.rm = TRUE)
    parts <- strsplit(f, "/", fixed = TRUE)[[1]]
    cn <- sub("_(fgsea|clusterProfiler)\\.csv$", "", basename(f)); ont <- sub("^GO_", "", parts[2])
    k <- if (!is.null(cnts) && identical(parts[1], attr(res_now, "method"))) cnts[cnts$ontology == ont & cnts$contrast == cn, , drop = FALSE] else NULL
    tags$tr(tags$td(cn), tags$td(gsea_method_label(parts[1])),
            tags$td(gsea_src_label(ont)), tags$td(basename(f)), tags$td(total), tags$td(n),
            tags$td(if (!is.null(k) && nrow(k)) k$filtered else "-"),
            if (isTRUE(attr(res_now, "simplified"))) tags$td(if (!is.null(k) && nrow(k)) k$final else "-"),
            tags$td(tags$a(icon("download"), href = gsea_res_url(f), download = basename(f),
                           class = "btn btn-xs btn-default", title = "Download this CSV")))
  })
  simp <- isTRUE(attr(res_now, "simplified"))
  tagList(
    helpText("Files: every term the run kept. 'After the filters' and 'After redundancy removal' count the terms the plots of the chosen method use (filters of the bar above)."),
    tags$table(class = "table table-condensed table-hover",
      tags$thead(tags$tr(tags$th("Gene set (contrast)"), tags$th("Method"), tags$th("Ontology"),
                         tags$th("Files"), tags$th("Total terms"), tags$th("Terms (padj < 0.05)"), tags$th("After the filters"),
                         if (simp) tags$th("After redundancy removal"), tags$th(""))),
      tags$tbody(trs)))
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
  fluidRow(column(3, selectInput(paste0(prefix, "_ont"), "Ontology", setNames(names(r), gsea_src_label(names(r))))),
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

# ---- enrichment plot: top pathways of one contrast as bars or dots, up / down / both, any metric on the axis ----
GSEA_FILL <- c("NES" = "NES", "-log10(q-value = adjusted p)" = "padj", "Count of intersecting genes" = "le", "Gene-set size" = "size")
output$gsea_nes_ctl <- renderUI(tagList(
  gsea_pick_ui("gn"),
  fluidRow(
    column(3, numericInput("gn_top", "Pathways per direction", 10, min = 1)),
    column(3, radioButtons("gn_dir", "Show", c("Both" = "both", "Only up (NES > 0)" = "up", "Only down (NES < 0)" = "down"), inline = FALSE)),
    column(3, selectInput("gn_x", "x axis", GSEA_METRICS), radioButtons("gn_style", "Style", c("Bars" = "bar", "Dots" = "dot"), inline = TRUE)),
    column(3, selectInput("gn_fill", "Colour", GSEA_FILL)))))
gsea_nes_obj <- reactive({
  d <- gsea_get("gn"); k <- input$gn_top %||% 10
  d <- gsea_nes_data(d, input$gn_dir %||% "both", k)
  validate(need(nrow(d) > 0, "No pathways in this direction at the current filters."))
  xk <- input$gn_x %||% "le"; fk <- input$gn_fill %||% "NES"; dots <- identical(input$gn_style, "dot")
  d$xval <- gsea_metric(d, xk)
  d$fillv <- switch(fk, padj = -log10(pmax(d$padj, 1e-300)), NES = d$NES, size = d$size, le = d$le_size)
  d$pathway <- factor(d$pathway, levels = d$pathway[order(d$xval)])
  flab <- names(GSEA_FILL)[match(fk, GSEA_FILL)]
  sc <- function(kind) {
    f <- if (kind == "fill") ggplot2::scale_fill_gradient2 else ggplot2::scale_colour_gradient2
    g <- if (kind == "fill") ggplot2::scale_fill_gradient else ggplot2::scale_colour_gradient
    if (identical(fk, "NES")) f(low = "blue", mid = "white", high = "red", midpoint = 0, name = flab) else g(low = "grey80", high = "red", name = flab)
  }
  p <- if (dots) ggplot(d, aes(xval, pathway, colour = fillv)) + geom_segment(aes(x = 0, xend = xval, yend = pathway), colour = "grey70") +
                   geom_point(size = 4) + sc("colour")
       else ggplot(d, aes(xval, pathway, fill = fillv)) + geom_col() + sc("fill")
  p + scale_y_discrete(labels = function(x) stringr::str_wrap(x, 50)) +
    geom_vline(xintercept = 0) + labs(x = gsea_metric_label(xk), y = NULL, title = paste("GSEA:", input$gn_cn)) + theme_bw(base_size = 13)
})
gsea_nes_h <- function() { d <- tryCatch(gsea_nes_obj()$data, error = function(e) NULL); if (is.null(d)) 400 else gsea_plot_h(d$pathway) }
output$gsea_nes_plot <- renderPlot(gsea_nes_obj(), res = 100, height = function() gsea_nes_h())
output$dl_gsea_nes <- downloadHandler(
  filename = function() paste0("GSEA_enrichment_", gsub("[^A-Za-z0-9]+", "_", input$gn_cn %||% "contrast"), "_", input$gn_ont %||% "", ".png"),
  content = function(file) ggplot2::ggsave(file, gsea_nes_obj(), width = 9, height = gsea_nes_h() / 100, dpi = 300, limitsize = FALSE))

# ---- grouped dot plot: x = contrast / ontology / direction / numerator / denominator, optional facets ----
GSEA_DOT_VARS <- c("Contrast" = "contrast", "Ontology" = "ontology", "Direction (sign of the NES)" = "direction",
                   "Group 1 of 'group 1 vs group 2'" = "numerator", "Group 2 of 'group 1 vs group 2'" = "denominator")
output$gsea_cmp_ctl <- renderUI({
  r <- gsea_res(); validate(need(!is.null(r), "No GSEA results yet."))
  cn <- unique(unlist(lapply(r, names)))
  tagList(
    fluidRow(
      column(4, checkboxGroupInput("gc_ont", "Ontologies", setNames(names(r), gsea_src_label(names(r))), selected = names(r), inline = TRUE)),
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

# ---- Manhattan plot: pathways along the x axis (block per ontology), significance on y, dot size = a second measure ----
GSEA_SIZE <- c("Count of intersecting genes" = "le", "Gene-set size" = "size", "|NES|" = "NES", "-log10(q-value)" = "lpadj")
output$gsea_man_ctl <- renderUI({
  r <- gsea_res(); validate(need(!is.null(r), "No GSEA results yet."))
  cn <- unique(unlist(lapply(r, names)))
  fluidRow(column(3, selectInput("gm_cn", "Contrast", cn)),
           column(3, checkboxGroupInput("gm_ont", "Ontologies", setNames(names(r), gsea_src_label(names(r))), selected = names(r), inline = TRUE)),
           column(2, selectInput("gm_y", "y axis", c("-log10(q-value = padj)" = "padj", "-log10(p-value)" = "pval"))),
           column(2, selectInput("gm_size", "Dot size", GSEA_SIZE)),
           column(2, numericInput("gm_lab", "Label the top N", 10, min = 0), checkboxInput("gm_shape", "Shape = direction", FALSE)))
})
gsea_man_obj <- reactive({
  r <- gsea_res(); req(r, input$gm_cn, input$gm_ont)
  yk <- input$gm_y %||% "padj"; d <- gsea_manhattan_data(r, input$gm_cn, input$gm_ont, yk)
  validate(need(!is.null(d) && nrow(d) > 0, "No pathways at the current filters."))
  sk <- input$gm_size %||% "le"
  d$sizev <- switch(sk, le = d$le_size, size = d$size, NES = abs(d$NES), lpadj = -log10(pmax(d$padj, 1e-300)))
  ctr <- tapply(d$x, d$ontology, mean)
  lab <- utils::head(d[order(-d$y), , drop = FALSE], input$gm_lab %||% 10)
  d$dir <- ifelse(d$NES > 0, "Activated", "Suppressed")
  shp <- isTRUE(input$gm_shape)
  ggplot(d, if (shp) aes(x, y, colour = ontology, size = sizev, shape = dir) else aes(x, y, colour = ontology, size = sizev)) + geom_point(alpha = 0.8) +
    (if (shp) scale_shape_manual(values = c(Activated = 17, Suppressed = 16), name = NULL)) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey40") +
    (if (nrow(lab)) ggrepel::geom_text_repel(data = lab, aes(label = stringr::str_wrap(pathway, 35)), size = 3, show.legend = FALSE,
                                             max.overlaps = Inf, box.padding = 0.4))  +
    scale_x_continuous(breaks = ctr, labels = names(ctr)) +
    scale_size_continuous(name = names(GSEA_SIZE)[match(sk, GSEA_SIZE)]) +
    labs(x = NULL, y = paste0("-log10(", if (yk == "padj") "q-value" else "p-value", ")"), colour = NULL, title = paste("GSEA:", input$gm_cn)) + theme_bw(base_size = 13) +
    theme(panel.grid.minor = element_blank())
})
output$gsea_man_plot <- renderPlot(gsea_man_obj(), res = 100)
output$dl_gsea_man <- downloadHandler(
  filename = function() paste0("GSEA_Manhattan_", gsub("[^A-Za-z0-9]+", "_", input$gm_cn %||% "contrast"), ".png"),
  content = function(file) ggplot2::ggsave(file, gsea_man_obj(), width = 11, height = 6, dpi = 300))

# ---- two-group comparison (as enrichplot::dotplot2): the best terms of two contrasts, mirrored around a centre line ----
GSEA_X2 <- c("Count of intersecting genes" = "le", "|NES|" = "NES", "-log10(q-value)" = "lpadj", "-log10(p-value)" = "lpval", "Gene-set size" = "size")
output$gsea_d2_ctl <- renderUI({
  r <- gsea_res(); validate(need(!is.null(r), "No GSEA results yet."))
  cn <- unique(unlist(lapply(r, names)))
  validate(need(length(cn) >= 2, "The comparison needs at least two contrasts."))
  fluidRow(column(2, selectInput("d2_ont", "Ontology", setNames(names(r), gsea_src_label(names(r))))),
           column(3, selectInput("d2_a", "Left side", cn, selected = cn[1])),
           column(3, selectInput("d2_b", "Right side", cn, selected = cn[2])),
           column(2, numericInput("d2_top", "Top pathways per side", 5, min = 1)),
           column(2, selectInput("d2_x", "x axis", GSEA_X2)))
})
gsea_d2_obj <- reactive({
  r <- gsea_res(); req(r, input$d2_ont, input$d2_a, input$d2_b)
  validate(need(input$d2_a != input$d2_b, "Choose two different contrasts."))
  xk <- input$d2_x %||% "le"
  d <- gsea_dot2_data(r, input$d2_ont, input$d2_a, input$d2_b, input$d2_top %||% 5, xk)
  validate(need(!is.null(d) && nrow(d) > 0, "No pathways at the current filters."))
  d$q <- -log10(pmax(d$padj, 1e-300))
  ggplot(d, aes(x, pathway, colour = q, size = le_size)) + geom_vline(xintercept = 0, linetype = 2) + geom_point() +
    scale_colour_gradient(low = "grey80", high = "red", name = "-log10(q-value)") +
    scale_size_continuous(name = "Intersecting genes") +
    scale_x_continuous(labels = function(v) abs(v), expand = expansion(mult = 0.1)) +
    scale_y_discrete(labels = function(x) stringr::str_wrap(x, 45)) +
    annotate("text", x = -Inf, y = Inf, label = stringr::str_wrap(input$d2_a, 28), hjust = -0.05, vjust = 1.5, fontface = "bold") +
    annotate("text", x = Inf, y = Inf, label = stringr::str_wrap(input$d2_b, 28), hjust = 1.05, vjust = 1.5, fontface = "bold") +
    labs(x = names(GSEA_X2)[match(xk, GSEA_X2)], y = NULL, title = paste(input$d2_a, "versus", input$d2_b),
         subtitle = "Terms selected separately within each contrast") + theme_bw(base_size = 13)
})
gsea_d2_h <- function() { d <- tryCatch(gsea_d2_obj()$data, error = function(e) NULL); if (is.null(d)) 400 else gsea_plot_h(levels(d$pathway), 190) }
output$gsea_d2_plot <- renderPlot(gsea_d2_obj(), res = 100, height = function() gsea_d2_h())
output$dl_gsea_d2 <- downloadHandler(
  filename = function() "GSEA_two_group_comparison.png",
  content = function(file) ggplot2::ggsave(file, gsea_d2_obj(), width = 11, height = gsea_d2_h() / 100, dpi = 300, limitsize = FALSE))

# ---- ridgeline plot: distribution of the ranking statistic of the leading-edge genes of each pathway ----
output$gsea_rg_ctl <- renderUI(tagList(
  gsea_pick_ui("gg"),
  fluidRow(column(3, numericInput("gg_top", "Number of pathways", 10, min = 1)),
           column(3, selectInput("gg_stat", "Shape", c("Density ridges" = "density_ridges", "Binned profile" = "binline"))),
           column(3, selectInput("gg_by", "Pathways ranked by", c("q-value (padj)" = "padj", "|NES|" = "NES"))))))
gsea_rg_obj <- reactive({
  validate(need(requireNamespace("ggridges", quietly = TRUE), "The ridgeline plot needs the package ggridges."))
  d <- gsea_get("gg"); st <- gsea_stats()[[input$gg_cn]]; req(st)
  d <- if (identical(input$gg_by, "NES")) d[order(-abs(d$NES)), , drop = FALSE] else d[order(d$padj, d$pval), , drop = FALSE]
  d <- utils::head(d, input$gg_top %||% 10)
  long <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
    g <- strsplit(d$leadingEdge[i], ";", fixed = TRUE)[[1]]; v <- st[intersect(g, names(st))]
    if (!length(v)) NULL else data.frame(pathway = d$pathway[i], stat = unname(v), padj = d$padj[i], stringsAsFactors = FALSE) }))
  validate(need(!is.null(long) && nrow(long) > 0, "No leading-edge genes found in the ranking."))
  long$pathway <- factor(long$pathway, levels = rev(d$pathway))
  g <- if (identical(input$gg_stat, "binline")) ggridges::geom_density_ridges(stat = "binline", bins = 30, scale = 0.95, alpha = 0.8)
       else ggridges::geom_density_ridges(scale = 0.95, alpha = 0.8)
  ggplot(long, aes(stat, pathway, fill = padj)) + g +
    scale_fill_gradient(low = "red", high = "blue", name = "q-value (padj)") +
    scale_y_discrete(labels = function(x) stringr::str_wrap(x, 50)) +
    labs(x = "Ranking statistic of the leading-edge genes", y = NULL, title = paste("GSEA:", input$gg_cn)) + theme_bw(base_size = 13)
})
gsea_rg_h <- function() { d <- tryCatch(gsea_rg_obj()$data, error = function(e) NULL); if (is.null(d)) 400 else gsea_plot_h(levels(d$pathway)) }
output$gsea_rg_plot <- renderPlot(gsea_rg_obj(), res = 100, height = function() gsea_rg_h())
output$dl_gsea_rg <- downloadHandler(
  filename = function() paste0("GSEA_ridgeline_", gsub("[^A-Za-z0-9]+", "_", input$gg_cn %||% "contrast"), ".png"),
  content = function(file) ggplot2::ggsave(file, gsea_rg_obj(), width = 9, height = gsea_rg_h() / 100, dpi = 300, limitsize = FALSE))

# ---- running score: enrichment curve, hits and ranked statistic of up to 5 pathways (GO sets are read from the OrgDb), genes can be labelled ----
output$gsea_rs_ctl <- renderUI(tagList(gsea_pick_ui("gr"), uiOutput("gr_paths_ui"),
  fluidRow(column(3, numericInput("gr_nlab", "Label the top N genes of each pathway", 0, min = 0)),
           column(5, textInput("gr_genes", "Label these genes (symbols or ids, comma separated)", "")))))
output$gr_paths_ui <- renderUI({
  d <- gsea_get("gr"); d <- d[order(d$padj, d$pval), , drop = FALSE]
  selectizeInput("gr_paths", "Pathways (up to 5)", d$pathway, selected = utils::head(d$pathway, 3), multiple = TRUE,
                 options = list(maxItems = 5), width = "100%")
})
gsea_rs_obj <- reactive({
  info <- gsea_run(); st <- gsea_stats()[[input$gr_cn]]
  req(info, st, length(input$gr_paths) > 0)
  d <- gsea_get("gr"); d <- d[match(input$gr_paths, d$pathway), , drop = FALSE]; d <- d[!is.na(d$pathway), , drop = FALSE]
  ont <- input$gr_ont; is_go <- ont %in% GSEA_GO_CODES
  validate(need(nrow(d) > 0 && (!is_go || !all(is.na(d$go_id))), "The running score needs GO terms with ids."))
  sets <- if (is_go) go_set_genes(info$orgdb, d$go_id, info$idt) else {
    gc <- geneset_collection(ont, info$orgdb, info$idt, info$gmt)          # same names as in the run
    setNames(gc$sets, make.unique(unname(gc$names[names(gc$sets)])))
  }
  gset <- function(i) if (is_go) sets[[d$go_id[i]]] else sets[[d$pathway[i]]]
  st <- sort(st, decreasing = TRUE)
  pn <- c("Running enrichment score", "Gene-set hits", "Ranked statistic")
  cv <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
    s <- gsea_running_score(st, gset(i)); s$gene <- names(st)
    s$label <- sprintf("%s (NES %.2f, q %.2g)", stringr::str_trunc(d$pathway[i], 70), d$NES[i], d$padj[i]); s$i <- i; s }))
  lv <- unique(cv$label); cv$label <- factor(cv$label, levels = lv)
  tk <- cv[cv$hit, ]; tk$ymin <- tk$i - 1; tk$ymax <- tk$i
  cv$panel <- factor(pn[1], levels = pn); tk$panel <- factor(pn[2], levels = pn)
  mt <- data.frame(rank = seq_along(st), stat = unname(st), panel = factor(pn[3], levels = pn))
  # labelled genes: the top N hits (by |statistic|) of every pathway and / or the genes typed in
  want <- trimws(strsplit(input$gr_genes %||% "", "[,;[:space:]]+")[[1]]); want <- want[nzchar(want)]
  nlab <- input$gr_nlab %||% 0
  lab <- NULL
  if (nlab > 0 || length(want)) {
    sym <- function(ids) {
      from <- switch(info$idt, ENSEMBL = "ENSEMBL", ENTREZID = "ENTREZ", NULL)
      if (is.null(from)) return(ids)
      tryCatch(id_to_symbol(ids, orgdb_to_key(info$orgdb), from), error = function(e) ids)
    }
    tk$symbol <- sym(tk$gene)
    top <- if (nlab > 0) do.call(rbind, lapply(split(tk, tk$i), function(x) utils::head(x[order(-abs(x$stat)), , drop = FALSE], nlab))) else NULL
    pick <- if (length(want)) tk[tolower(tk$symbol) %in% tolower(want) | tolower(tk$gene) %in% tolower(want), , drop = FALSE] else NULL
    lab <- unique(rbind(top, pick))
  }
  p <- ggplot() +
    geom_hline(data = data.frame(panel = factor(pn[1], levels = pn)), aes(yintercept = 0), colour = "grey70") +
    geom_line(data = cv, aes(rank, ES, colour = label), linewidth = 0.8) +
    geom_segment(data = tk, aes(rank, ymin, xend = rank, yend = ymax, colour = label), show.legend = FALSE) +
    geom_area(data = mt, aes(rank, stat), fill = "grey60")
  if (!is.null(lab) && nrow(lab))
    p <- p + ggrepel::geom_text_repel(data = lab, aes(rank, ymax, label = symbol, colour = label), size = 3, show.legend = FALSE,
                                      nudge_y = 0.4, direction = "x", min.segment.length = 0, max.overlaps = Inf, segment.size = 0.3)
  p + facet_wrap(~panel, ncol = 1, scales = "free_y") +                        # the panel titles sit on top: they always fit
    scale_colour_discrete(labels = function(x) stringr::str_wrap(x, 60)) +
    labs(x = "Rank in the ordered gene list", y = NULL, colour = NULL, title = stringr::str_wrap(paste("GSEA:", input$gr_cn), 70)) +
    theme_bw(base_size = 13) + theme(legend.position = "bottom", legend.direction = "vertical", strip.text = element_text(hjust = 0, face = "bold"),
                                     plot.title = element_text(size = 13))
})
output$gsea_rs_plot <- renderPlot(gsea_rs_obj(), res = 100, height = function() 640 + 20 * length(input$gr_paths))
output$dl_gsea_rs <- downloadHandler(
  filename = function() paste0("GSEA_running_score_", gsub("[^A-Za-z0-9]+", "_", input$gr_cn %||% "contrast"), ".png"),
  content = function(file) ggplot2::ggsave(file, gsea_rs_obj(), width = 9, height = 8, dpi = 300))
