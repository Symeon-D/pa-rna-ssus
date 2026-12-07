# ==========================================================
# Shared helpers (no dependency on the retired Pro-teus helper package)
# ==========================================================

`%||%` <- function(a, b) if (is.null(a)) b else a

SEED <- 1999L        # fixed seed of every random step (SVA, GSEA permutations ...), so results are reproducible

read_table_any <- function(path, name) {
  ext <- tolower(tools::file_ext(name))
  if (ext %in% c("xlsx", "xls")) {
    as.data.frame(readxl::read_excel(path))
  } else {
    sep <- if (ext %in% c("tsv", "txt")) "\t" else ","
    read.table(path, header = TRUE, sep = sep, quote = "\"", comment.char = "",
               check.names = FALSE, stringsAsFactors = FALSE, fill = TRUE)
  }
}

auto_colors <- function(levels_vec, pal = "Set2") {
  n <- length(levels_vec)
  base <- RColorBrewer::brewer.pal(max(3, min(n, 8)), pal)
  cols <- if (n <= 8) base[seq_len(n)] else grDevices::colorRampPalette(base)(n)
  setNames(cols, levels_vec)
}

# Several of your functions write PNGs into the working directory with fixed names.
# This runs such a function inside a throw-away directory and returns the result
# plus the PNG(s) it produced, so the app can show / offer them for download.
run_in_tmpdir <- function(fun) {
  td <- tempfile("run_"); dir.create(td)
  owd <- setwd(td); on.exit(setwd(owd), add = TRUE)
  val <- fun()
  list(value = val, files = list.files(td, pattern = "\\.png$", full.names = TRUE))
}

stage_key <- function(m) paste(dim(m), sum(is.na(m)), round(sum(m, na.rm = TRUE), 3), collapse = "_")

# data-URI download links (no server round trip): used for the small per-row download icons
uri_escape <- function(txt) if (requireNamespace("curl", quietly = TRUE)) curl::curl_escape(txt) else utils::URLencode(txt, reserved = TRUE)
csv_data_uri <- function(df) {
  txt <- paste(utils::capture.output(utils::write.csv(df, row.names = FALSE)), collapse = "\n")
  paste0("data:text/csv;charset=utf-8,", uri_escape(enc2utf8(txt)))
}

# ---- compact controls: width follows the longest of title / options ----
fit_w <- function(label, choices = NULL, min = 5, pad = 3.2) {
  n <- max(nchar(as.character(c(label, choices))), 1L)
  paste0(round(max(min, 0.56 * n + pad), 1), "em")
}
ctl_row <- function(...) shiny::div(style = "display:flex; flex-wrap:wrap; gap:14px; align-items:flex-end;", ...)
ctl_dd  <- function(label, ..., btn = "Select contrasts")
  shiny::div(style = "margin-bottom:15px;", shiny::tags$label(label), shiny::br(),
             shinyWidgets::dropdownButton(label = btn, circle = FALSE, status = "default", inline = TRUE, ...))

# small "reset" button; starts disabled (the value is at its default) - the server enables it when the value changes
rst_btn <- function(id, disabled = TRUE) {
  if (disabled) shiny::actionButton(paste0("rst_", id), "reset", class = "btn-xs", disabled = NA)
  else shiny::actionButton(paste0("rst_", id), "reset", class = "btn-xs")
}
# label with its reset button on the same line
lab_rst <- function(label, id, btn = rst_btn(id))
  shiny::div(style = "display:flex; align-items:center; gap:8px; margin-bottom:2px;",
             shiny::tags$label(label, style = "margin:0;"), btn)

# x reordered like `preferred`; elements missing from `preferred` follow in their own order
order_like <- function(x, preferred) c(intersect(preferred, x), setdiff(x, preferred))
