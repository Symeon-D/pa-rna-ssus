tab_norm <- function() {
  tabPanel("2. Filter & normalize", sidebarLayout(
    sidebarPanel(width = 3,
      uiOutput("norm_side_ui")),
    mainPanel(width = 9,
      uiOutput("pipeline_status_norm"),
      uiOutput("norm_main_ui"))
  ))
}
