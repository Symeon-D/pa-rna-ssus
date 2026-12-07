# input types offered in the Data tab
INPUT_MODES <- c("Count table (genes x samples)" = "counts",
                 "featureCounts file" = "featurecounts",
                 "STAR ReadsPerGene files" = "star",
                 "Salmon output (zip of the sample folders)" = "salmon_zip",
                 "Pre-normalised table (CPM / TPM / log)" = "norm")

tab_data <- function() {
  tabPanel("1. Data",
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
      .sort-wrap { display: inline-block; margin-left: 5px; line-height: 0.9; vertical-align: middle; }
      .sort-ico { display: block; font-size: 11px; color: #bbb; cursor: pointer; } .sort-ico:hover { color: #337ab7; } .sort-ico.sort-on { color: #d9534f; }
      #meta_dt table.dataTable thead th { background-image: none !important; cursor: text; }
      #meta_dt table.dataTable thead th::before, #meta_dt table.dataTable thead th::after, #meta_dt .dt-column-order { display: none !important; }
      tr.row-excl td { opacity: .35; } tr.row-excl td:first-child { opacity: 1; }
      .qc-cell h5 { margin: 2px 0; font-weight: 600; }
      .qc-cell { margin-bottom: 4px; }")),
    uiOutput("pipeline_status_data"),
    fluidRow(
      # ---- left: uploads, group definition, filter, colours, QC options ----
      column(3, wellPanel(style = "max-height: 86vh; overflow-y: auto;",
        h4("Upload"),
        actionButton("load_demo", "Load demo data", icon = icon("flask"), class = "btn-info"),
        hr(),
        selectInput("input_mode", "Input type", INPUT_MODES, selected = "counts"),
        selectInput("organism", "Organism", organism_choices(), selected = "mouse"),
        uiOutput("input_ui"),
        uiOutput("gene_col_ui"),
        uiOutput("log2_ui"),
        fileInput("meta_file", "Sample info file (optional)", width = "100%",
                  accept = c(".csv", ".tsv", ".txt", ".xlsx", ".xls")),
        uiOutput("sample_col_ui"),
        h4("Group definition"),
        uiOutput("group_vars_ui"),
        uiOutput("group_colors_ui"))),
      # ---- right: the uploaded data (QC, outliers, filtering and normalization are in tab 2) ----
      column(9, tabsetPanel(id = "data_tabs", selected = "Expression data",
        tabPanel("Expression data", br(), uiOutput("data_status"),
                 helpText("Double-click a cell to edit it. Click a column header to rename the column (Enter to confirm). ",
                          "Click the eye icon at the start of a row to hide that gene from the analysis (e.g. rRNA, mitochondrial or spike-in genes); use the search box to find them."),
                 uiOutput("excl_gene_ui"),
                 DT::DTOutput("expr_dt")),
        tabPanel("Sample info (with Group)", br(),
                 tags$script(HTML("function groupAct(i, a) { Shiny.setInputValue('g_action', {i: i, a: a, t: Date.now()}, {priority: 'event'}); }")),
                 helpText("Double-click a cell to fix a value; click a header to rename the column. ",
                          "Samples are matched to the expression columns by name. Without an uploaded file the table is built here; an uploaded sample info file replaces it."),
                 wellPanel(style = "padding:10px;",
                   h5("Remove samples from the analysis"),
                   helpText(icon("eye"), " Click the eye icon at the start of a row of the table below to remove that sample; ",
                            "it turns into a crossed-out eye and the row fades. Click it again to restore the sample. ",
                            "Use the search box of the table to find samples."),
                   helpText("Removed samples are ignored by every tab (filter, normalization, imputation, SVA, DE, heatmap, ...). ",
                            "Changing the list resets the filter, normalization, imputation and the analysis results."),
                   actionButton("excl_restore_all", "Restore all samples", class = "btn-sm"),
                   uiOutput("excl_status")),
                 uiOutput("meta_tools_ui"),
                 DT::DTOutput("meta_dt"), br(), h5("Groups (order of the samples in the plots)"), uiOutput("group_order_ui"))))
    )
  )
}
