# ---- Flame (https://flame-enrich.org): sidebar + main panel inside tab 6 ----
# the new browser tab is opened synchronously on click (avoids pop-up blockers); the server sends the workspace link once
# the lists have been loaded and the runs started (same mechanism as ORA-cle)
FLAME_JS <- "
function flameOpen() {
  window._flameWin = window.open('about:blank', '_blank');
  Shiny.setInputValue('flame_open', {t: Date.now()}, {priority: 'event'});
}
$(function() {
  Shiny.addCustomMessageHandler('flame_go', function(url) {
    if (window._flameWin && !window._flameWin.closed) window._flameWin.location.href = url;
    else window.open(url, '_blank');
  });
  Shiny.addCustomMessageHandler('flame_fail', function(msg) {
    if (window._flameWin && !window._flameWin.closed) window._flameWin.close();
  });
});"

FLAME_SRC_ORA  <- c("GO biological process" = "GO:BP", "GO molecular function" = "GO:MF", "GO cellular component" = "GO:CC",
                    "KEGG" = "KEGG", "Reactome" = "REAC", "WikiPathways" = "WP", "Human Phenotype Ontology" = "HP")
FLAME_SRC_GSEA <- c("Hallmark" = "HALLMARK", "GO biological process" = "GO:BP", "GO molecular function" = "GO:MF",
                    "GO cellular component" = "GO:CC", "Reactome" = "REAC", "KEGG" = "KEGG", "WikiPathways" = "WP")

flame_sidebar <- function() {
  tagList(
    hr(), h4("Flame"),
    helpText("Loads gene lists into a ", tags$a(href = "https://flame-enrich.org", target = "_blank", "Flame"),
             " workspace (eight enrichment tools, comparison of several lists, networks, heatmaps, ...), optionally starts the enrichment ",
             "there and opens the workspace in a new tab. Organism and gene id type are taken from above."),
    uiOutput("flame_avail"),
    uiOutput("flame_sets_ui"),
    uiOutput("flame_ranks_ui"),
    checkboxGroupInput("flame_tools", "Enrichment tools", FLAME_TOOLS, selected = "gprofiler", inline = TRUE),
    helpText("STRING takes up to 500 entries per list, PANTHER up to 3000; Flame skips tools that do not support the organism."),
    checkboxGroupInput("flame_sources", "Annotation sources (gene sets)", FLAME_SRC_ORA,
                       selected = c("GO:BP", "KEGG", "REAC"), inline = TRUE),
    conditionalPanel("input.flame_ranks && input.flame_ranks.length > 0",
      checkboxGroupInput("flame_gsea_sources", "Gene-set collections for GSEA (clusterProfiler)", FLAME_SRC_GSEA,
                         selected = c("HALLMARK", "GO:BP"), inline = TRUE)),
    checkboxInput("flame_bg", "Use the genes tested in the differential analysis as background (tools that support it)", TRUE),
    numericInput("flame_thr", "Significance threshold", 0.05, min = 0, max = 1, step = 0.01),
    checkboxInput("flame_run", "Start the enrichment in Flame now (otherwise only the lists are loaded)", TRUE),
    tags$button(type = "button", class = "btn btn-success", onclick = "flameOpen()",
                title = "Sends the lists to Flame and opens the workspace in a new tab",
                icon("paper-plane"), " Send to Flame and open"),
    div(class = "alert alert-info", style = "margin-top:10px; padding:8px;",
        icon("info-circle"), " The gene names of the chosen lists (and the statistics of the ranked lists) are sent to the Flame server. ",
        "The workspace link is private, but anyone who has it can open the workspace; Flame keeps it for about 30 days. ",
        "Use a self-hosted Flame by setting the environment variable ", tags$code("FLAME_SERVER"), "."))
}

flame_main_panel <- function() uiOutput("flame_summary_ui")
