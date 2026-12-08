# ======================= Flame (https://flame-enrich.org) =======================
# Gene sets (up / down / Venn regions / heatmap clusters / custom) and the ranked lists of the contrasts go to a Flame
# workspace through its REST API (functions/flame.R). The browser tab opens on the workspace link.
flame_ws <- reactiveVal(NULL)       # last export: list(ws, link, retention, lists, n_runs, notes)
flame_status <- reactiveVal(NULL)   # table of the runs of that workspace

output$flame_avail <- renderUI({
  miss <- c("httr", "jsonlite")[!vapply(c("httr", "jsonlite"), requireNamespace, logical(1), quietly = TRUE)]
  if (!length(miss)) return(NULL)
  div(class = "alert alert-warning", "Missing R packages: ", strong(paste(miss, collapse = ", ")))
})

output$flame_sets_ui <- renderUI({
  s <- ora_all_sets()
  selectizeInput("flame_sets", "Gene sets (over-representation)", multiple = TRUE,
                 selected = intersect(isolate(input$flame_sets), names(s)),
                 choices = setNames(names(s), paste0(names(s), " (", lengths(s), ")")))
})
output$flame_ranks_ui <- renderUI({
  if (is.null(de_res())) return(helpText("Ranked lists for GSEA appear once the differential analysis has run (tab 4)."))
  cn <- de_res()$single_names
  checkboxGroupInput("flame_ranks", "Ranked lists for GSEA (test statistic of each contrast)",
                     choices = cn, selected = intersect(isolate(input$flame_ranks), cn))
})

observeEvent(input$flame_open, {
  fail <- function(msg, type = "error") {
    session$sendCustomMessage("flame_fail", "")
    showNotification(msg, type = type, duration = 10)
  }
  if (!all(vapply(c("httr", "jsonlite"), requireNamespace, logical(1), quietly = TRUE)))
    return(fail("The R packages httr and jsonlite are needed."))
  s <- ora_all_sets()[input$flame_sets %||% character(0)]
  rk <- input$flame_ranks %||% character(0)
  if (!length(s) && !length(rk)) return(fail("Select at least one gene set or one ranked list.", "warning"))
  run <- isTRUE(input$flame_run)
  if (run && !length(input$flame_tools) && length(s))
    return(fail("Choose at least one enrichment tool (or untick 'Start the enrichment now').", "warning"))
  if (run && length(s) && !length(input$flame_sources))
    return(fail("Choose at least one annotation source.", "warning"))
  if (run && length(rk) && !length(input$flame_gsea_sources))
    return(fail("Choose at least one gene-set collection for GSEA.", "warning"))
  org <- orgdb_info(input$ora_org); idt <- ora_id_type()
  if (is.null(org)) return(fail("Unknown organism."))
  s <- lapply(s, function(g) unique(strip_ids(g, idt)))
  ranks <- list()
  if (length(rk)) {
    rr <- tryCatch(gsea_rankings(rk), error = function(e) NULL)
    if (is.null(rr)) return(fail("The ranked lists could not be computed - run the differential analysis first."))
    ranks <- lapply(rr, flame_prep_rank, idt = idt)
  }
  bg <- if (isTRUE(input$flame_bg)) ora_bg_genes() else NULL
  thr <- input$flame_thr; if (is.null(thr) || is.na(thr)) thr <- 0.05
  res <- withProgress(message = "Sending to Flame", value = 0.2, {
    tryCatch(flame_send(sets = s, ranks = ranks, background = bg, taxid = org$taxid, idformat = flame_idformat(idt),
                        tools = input$flame_tools, sources = input$flame_sources,
                        gsea_sources = input$flame_gsea_sources %||% "HALLMARK", threshold = thr, run = run,
                        progress = function(m) setProgress(detail = m)),
             error = function(e) conditionMessage(e))
  })
  if (is.character(res)) return(fail(res))
  if (!nrow(res$lists)) {
    flame_ws(res); flame_status(NULL)
    return(fail(paste("No list was accepted by Flame.", paste(res$notes, collapse = " ")), "error"))
  }
  flame_ws(res); flame_status(NULL)
  session$sendCustomMessage("flame_go", res$link)
  updateTabsetPanel(session, "enrich_main", selected = "Flame")
  showNotification(sprintf("Flame workspace ready: %d list(s)%s.", nrow(res$lists),
                           if (res$n_runs > 0) sprintf(", %d run(s) started", res$n_runs) else ""), type = "message")
})

# run status: polled every 5 s while a run is still queued / running, then it stops
observe({
  w <- flame_ws(); req(w$ws, w$n_runs > 0)
  st <- isolate(flame_status())
  if (!is.null(st) && nrow(st) && all(st$Status %in% c("complete", "error"))) return()
  invalidateLater(5000)
  flame_status(tryCatch(flame_runs(w$ws), error = function(e) st))
})
observeEvent(input$flame_refresh, {
  w <- flame_ws(); req(w$ws)
  flame_status(tryCatch(flame_runs(w$ws), error = function(e) { showNotification(conditionMessage(e), type = "error"); flame_status() }))
})

output$flame_summary_ui <- renderUI({
  w <- flame_ws()
  if (is.null(w))
    return(div(
      h4("Flame"),
      p("Flame (Pavlopoulos lab) runs g:Profiler, clusterProfiler, Enrichr, WebGestalt, PANTHER, GeneCodis, STRING and Reactome on a gene list, ",
        "compares the results of several lists (UpSet, bubble plots, heatmaps, consensus ranking), draws networks and exports the figures."),
      tags$ol(
        tags$li("Choose gene sets (e.g. the up- and down-regulated genes of a contrast) and / or ranked lists (GSEA) in the sidebar."),
        tags$li("Choose the tools and annotation sources, then press ", strong("Send to Flame and open"), "."),
        tags$li("The lists are loaded, the enrichment runs are started and the workspace opens in a new tab. This page shows what was sent and the state of the runs.")),
      helpText("Needs an internet connection. The first time Flame can take a few seconds per list.")))
  tagList(
    if (nrow(w$lists))
      div(class = "alert alert-success", icon("check"), " Workspace: ",
          tags$a(href = w$link, target = "_blank", w$link),
          sprintf(" - kept by Flame for about %s days; anyone with this link can open it.", w$retention)),
    h5("Lists loaded"), tableOutput("flame_lists_tbl"),
    if (w$n_runs > 0) tagList(h5("Enrichment runs"),
                              actionButton("flame_refresh", "Refresh status", class = "btn-xs"), tableOutput("flame_runs_tbl")),
    if (length(w$notes)) div(class = "alert alert-warning", strong("Notes"), tags$ul(lapply(w$notes, tags$li))))
})
output$flame_lists_tbl <- renderTable({ w <- flame_ws(); req(w); w$lists }, striped = TRUE, spacing = "xs")
output$flame_runs_tbl <- renderTable({
  st <- flame_status()
  if (is.null(st)) data.frame(Status = "Waiting for Flame ...") else st
}, striped = TRUE, spacing = "xs")
