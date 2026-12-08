ORA_SITE <- "https://symeon-d.github.io/ora-cle/"

# opens the ORA-cle in a tab opened synchronously on click (avoids pop-up blockers), then
# the server sends the final URL once the Gist has been created
ORA_JS <- "
function oraOpen(i) {
  window._oraWin = window.open('about:blank', '_blank');
  Shiny.setInputValue('ora_open', {i: i, t: Date.now()}, {priority: 'event'});
}
$(function() {
  Shiny.addCustomMessageHandler('ora_go', function(url) {
    if (window._oraWin && !window._oraWin.closed) window._oraWin.location.href = url;
    else window.open(url, '_blank');
  });
  Shiny.addCustomMessageHandler('ora_fail', function(msg) {
    if (window._oraWin && !window._oraWin.closed) window._oraWin.close();
  });
});"

ora_main_panel <- function() {
  tabsetPanel(id = "ora_tabs",
    tabPanel("Result files", br(), uiOutput("ora_files_ui"),
             downloadButton("dl_ora_csvs", "Download All CSVs"),
             downloadButton("dl_ora_zip", "Download everything (CSVs + plots, ZIP)")),
    tabPanel("Quick view", br(), uiOutput("ora_quick_ui"),
             plotOutput("ora_quick_plot", height = "auto"),
             downloadButton("dl_ora_quick", "Download PNG")),
    tabPanel("Multi-cluster plot", br(), uiOutput("ora_mc_ui"), uiOutput("mc_sets_ui"),
             uiOutput("mc_shapes_ui"),
             plotOutput("ora_mc_plot", height = "auto"),
             downloadButton("dl_ora_mc", "Download PNG")),
    tabPanel("Simplified", br(), uiOutput("simp_ui")))
}

gsea_main_panel <- function() {
  tagList(
    uiOutput("gsea_bar"),
    tabsetPanel(id = "gsea_tabs",
      tabPanel("Result files", br(), uiOutput("gsea_files_ui"),
               downloadButton("dl_gsea_csvs", "Download All CSVs")),
      tabPanel("Enrichment plot", br(), uiOutput("gsea_nes_ctl"),
               plotOutput("gsea_nes_plot", height = "auto"), downloadButton("dl_gsea_nes", "Download PNG")),
      tabPanel("Comparison plot", br(), uiOutput("gsea_cmp_ctl"),
               plotOutput("gsea_cmp_plot", height = "auto"), downloadButton("dl_gsea_cmp", "Download PNG")),
      tabPanel("Two-group comparison", br(), uiOutput("gsea_d2_ctl"),
               plotOutput("gsea_d2_plot", height = "auto"), downloadButton("dl_gsea_d2", "Download PNG")),
      tabPanel("Manhattan plot", br(), uiOutput("gsea_man_ctl"),
               plotOutput("gsea_man_plot", height = "520px"), downloadButton("dl_gsea_man", "Download PNG")),
      tabPanel("Ridgeline plot", br(), uiOutput("gsea_rg_ctl"),
               plotOutput("gsea_rg_plot", height = "auto"), downloadButton("dl_gsea_rg", "Download PNG")),
      tabPanel("Running score", br(), uiOutput("gsea_rs_ctl"),
               plotOutput("gsea_rs_plot", height = "auto"), downloadButton("dl_gsea_rs", "Download PNG"))))
}

tab_ora <- function() {
  has <- function(m) sprintf("input.enrich_modules && input.enrich_modules.indexOf('%s') > -1", m)
  tabPanel("6. Pathway enrichment", tags$script(HTML(ORA_JS)), tags$script(HTML(FLAME_JS)), sidebarLayout(
    sidebarPanel(width = 4, style = "max-height: 90vh; overflow-y: auto;",
      uiOutput("ora_avail"),
      checkboxGroupInput("enrich_modules", "Analysis", c("ORA" = "ora", "GSEA" = "gsea", "Flame (web tool)" = "flame"),
                         selected = "ora", inline = TRUE),
      selectInput("ora_org", "Organism (follows the Data tab)", orgdb_choices(), selected = "org.Mm.eg.db"),
      uiOutput("ora_idtype_ui"),
      # ---------------- ORA settings ----------------
      conditionalPanel(has("ora"),
        h4("ORA"),
        uiOutput("ora_sets_ui"),
        radioButtons("ora_bg", "Background (universe)",
                     c("Genes tested in the differential analysis (recommended)" = "all", "None (tool default: whole genome)" = "none"),
                     selected = "all"),
        uiOutput("ora_bg_note"),
        h5("Methods"),
        checkboxGroupInput("ora_method", NULL, ORA_METHOD_CHOICES, selected = "gprofiler", inline = TRUE),
        selectizeInput("ora_ont", "Annotation sources", choices = source_choices(), selected = "GO:BP", multiple = TRUE),
        conditionalPanel("input.ora_ont && input.ora_ont.indexOf('CUSTOM') > -1",
          fileInput("ora_gmt", "Your gene sets (GMT file)", accept = c(".gmt", ".txt")),
          helpText("Tab separated: name, description, genes. The genes must be written like the gene names of the app.")),
        uiOutput("ora_src_note"),
        conditionalPanel("input.ora_method && input.ora_method.indexOf('gprofiler') > -1",
          checkboxGroupInput("ora_corr", "Correction (g:Profiler)", c("gSCS", "fdr", "bonferroni"),
                             selected = "gSCS", inline = TRUE)),
        conditionalPanel("input.ora_method && input.ora_method.indexOf('clusterprofiler') > -1",
          checkboxGroupInput("ora_cp_corr", "Correction (clusterProfiler)",
                             c("BH", "bonferroni", "holm", "hochberg", "hommel", "BY"),
                             selected = "BH", inline = TRUE)),
        fluidRow(
          column(4, numericInput("ora_min_genes", "Min genes", 3, min = 1)),
          column(4, numericInput("ora_min_ts", "Min term size", 10, min = 1)),
          column(4, numericInput("ora_max_ts", "Max term size", NA, min = 1))),
        helpText("Blank = no limit."),
        numericInput("ora_top_n", "Top N terms (blank = all)", NA),
        checkboxInput("ora_simplify", "Simplify with rrvgo (GO sources)", FALSE),
        conditionalPanel("input.ora_simplify",
          numericInput("ora_rrvgo", "rrvgo threshold", 0.7, min = 0, max = 1, step = 0.05)),
        checkboxInput("ora_cp_simplify", "simplify with clusterProfiler::simplify (GO sources)", FALSE),
        conditionalPanel("input.ora_cp_simplify",
          numericInput("ora_cp_cutoff", "simplify cutoff", 0.7, min = 0, max = 1, step = 0.05)),
        actionButton("run_ora", "Run ORA", class = "btn-success")),
      # ---------------- GSEA settings ----------------
      conditionalPanel(has("gsea"),
        hr(), h4("GSEA"),
        helpText("Ranks genes by the test statistic of each contrast: moderated t (limma), signed sqrt(F) (edgeR) or Wald statistic (DESeq2). GO gene sets come from the organism database."),
        checkboxGroupInput("gsea_methods", "Methods", GSEA_METHODS, selected = "fgsea"),
        uiOutput("gsea_contrasts_ui"),
        selectizeInput("gsea_ont", "Gene-set sources", choices = gsea_source_choices(), selected = "BP", multiple = TRUE),
        conditionalPanel("input.gsea_ont && input.gsea_ont.indexOf('CUSTOM') > -1",
          fileInput("gsea_gmt", "Your gene sets (GMT file)", accept = c(".gmt", ".txt")),
          helpText("Tab separated: name, description, genes. The genes must be written like the gene names of the app.")),
        helpText("MSigDB sets come from the msigdbr package (human and mouse natively, other species through orthologs); redundancy removal by rrvgo / simplify applies to GO only, the Jaccard filter to every source."),
        fluidRow(
          column(4, numericInput("gsea_min", "Min size", 10, min = 1)),
          column(4, numericInput("gsea_max", "Max size", 500, min = 1)),
          column(4, numericInput("gsea_nperm", "Permutations", 10000, min = 100, step = 1000))),
        numericInput("gsea_padj", "Keep padj <= (blank = keep all)", 0.05, min = 0, max = 1, step = 0.01),
        actionButton("run_gsea", "Run GSEA", class = "btn-success")),
      # ---------------- Flame (external web tool) ----------------
      conditionalPanel(has("flame"), flame_sidebar())
    ),
    mainPanel(uiOutput("enrich_tabs"))
  ))
}
