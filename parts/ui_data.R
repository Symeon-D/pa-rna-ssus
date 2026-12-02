# input types offered in the Data tab; the local-folder option is only available when the app runs on the user's own machine
INPUT_MODES <- c("Count table (genes x samples)" = "counts",
                 "featureCounts file" = "featurecounts",
                 "STAR ReadsPerGene files" = "star",
                 "Salmon output (zip of the sample folders)" = "salmon_zip",
                 if (isTRUE(getOption("parnassus.local_paths", interactive()))) c("Salmon output (local folder)" = "salmon_dir"),
                 "Pre-normalised table (CPM / TPM / log)" = "norm")

tab_data <- function() {
  tabPanel("1. Data & QC",
    tags$script(HTML("
      Shiny.addCustomMessageHandler('excl_icons', function(m) {
        var el = $('#' + m.id), tb = el.find('.dataTables_scrollBody table.dataTable');
        if (!tb.length) tb = el.find('table.dataTable').first();
        if (!tb.length || !$.fn.dataTable.isDataTable(tb[0])) return;
        var t = tb.DataTable(), h = [].concat(m.html);
        t.rows().every(function(i) { var d = this.data(); if (h[i] !== undefined && d[0] !== h[i]) { d[0] = h[i]; this.data(d); } });
        t.draw(false);
      });")),
    tags$style(HTML("
      .data-scroll { height: calc(100vh - 300px); overflow: auto; scrollbar-width: thin; border: 1px solid #eee; }
      .data-scroll::-webkit-scrollbar { width: 8px; height: 8px; }
      .data-scroll::-webkit-scrollbar-thumb { background: #bbb; border-radius: 4px; }
      .expr-tbl th, .expr-tbl td { padding: 2px 5px !important; white-space: nowrap; }
      .excl-ico { cursor: pointer; color: #337ab7; } .excl-on { color: #a94442; }
      tr.row-excl td { opacity: .35; } tr.row-excl td:first-child { opacity: 1; }
      .qc-cell h5 { margin: 2px 0; font-weight: 600; }
      .qc-cell { margin-bottom: 4px; }")),
    uiOutput("pipeline_status_data"),
    fluidRow(
      # ---- left: uploads, group definition, filter, colours, QC options ----
      column(3, wellPanel(style = "max-height: 86vh; overflow-y: auto;",
        h4("Upload"),
        actionButton("load_demo", "Load demo data", icon = icon("flask"), class = "btn-info"),
        numericInput("global_seed", "Random seed (used by every module)", 42, width = "100%"),
        hr(),
        selectInput("input_mode", "Input type", INPUT_MODES, selected = "counts"),
        selectInput("organism", "Organism", organism_choices(), selected = "mouse"),
        uiOutput("input_ui"),
        uiOutput("gene_col_ui"),
        uiOutput("log2_ui"),
        fileInput("meta_file", "Sample info file", width = "100%",
                  accept = c(".csv", ".tsv", ".txt", ".xlsx", ".xls")),
        uiOutput("sample_col_ui"),
        h4("Group definition"),
        uiOutput("group_vars_ui"),
        uiOutput("filter_ui"),
        uiOutput("group_colors_ui"),
        uiOutput("qc_opts_ui"))),
      # ---- right: 2 x 2 QC grid + data inspection ----
      column(9, tabsetPanel(id = "data_tabs", selected = "Expression data",
        tabPanel("Expression data", br(), uiOutput("data_status"),
                 helpText("Double-click a cell to edit it. Click a column header to rename the column (Enter to confirm). ",
                          "Click the eye icon at the start of a row to hide that gene from the analysis (e.g. rRNA, mitochondrial or spike-in genes); use the search box to find them."),
                 uiOutput("excl_gene_ui"),
                 DT::DTOutput("expr_dt")),
        tabPanel("Sample info (with Group)", br(),
                 helpText("Double-click a cell to fix a value; click a header to rename the column. ",
                          "Samples are matched to the expression columns by name."),
                 wellPanel(style = "padding:10px;",
                   h5("Remove samples from the analysis"),
                   helpText(icon("eye"), " Click the eye icon at the start of a row of the table below to remove that sample; ",
                            "it turns into a crossed-out eye and the row fades. Click it again to restore the sample. ",
                            "Use the search box of the table to find samples."),
                   helpText("Removed samples are ignored by every tab (filter, normalization, imputation, SVA, DE, heatmap, ...). ",
                            "Changing the list resets the filter, normalization, imputation and the analysis results."),
                   actionButton("excl_restore_all", "Restore all samples", class = "btn-sm"),
                   uiOutput("excl_status")),
                 DT::DTOutput("meta_dt"), br(), h5("Groups"), tableOutput("group_counts")),
        tabPanel("QC plots", br(), uiOutput("qc_grid_ui")),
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
              h5("Flagged samples"), tableOutput("out_table"))))))
    )
  )
}
