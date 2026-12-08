`%||%` <- function(a, b) if (is.null(a)) b else a
# make_manifest.R -- run from the app folder whenever dependencies change:
#   source("make_manifest.R")
# Creates manifest.json, the file Posit Connect Cloud uses to install packages.
stopifnot(file.exists("app.R"), dir.exists("functions"), dir.exists("parts"))
for (p in c("BiocManager", "rsconnect", "renv", "jsonlite"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)

# CRITICAL: make Bioconductor visible, otherwise Bioconductor packages are recorded
# wrongly / left out (this is what broke the shinyapps.io deployment).
options(repos = BiocManager::repositories())
cat("R version:", as.character(getRversion()), " Bioconductor:", as.character(BiocManager::version()), "\n")

rsconnect::writeManifest(appDir = ".", appPrimaryDoc = "app.R", verbose = TRUE)

# ---- sanity checks on the result ----
m <- jsonlite::fromJSON("manifest.json", simplifyVector = FALSE)
src <- vapply(m$packages, function(x) as.character(x$Source %||% x$description$Source %||% "?"), "")
cat("\nPackages in manifest:", length(src), "\n"); print(table(src))

# Every package the code refers to (library / require / requireNamespace / pkg::fun) plus the species databases
# (loaded by name at run time) must be in the manifest. The list is read from the code, so a new package is checked
# without editing this file. Words in front of "::" that are not installed packages are ignored.
code <- c("app.R", list.files(c("functions", "parts"), pattern = "\\.R$", full.names = TRUE, recursive = TRUE))
txt <- sub("(^|[^\"'])#.*$", "\\1", unlist(lapply(code, readLines, warn = FALSE)))      # comments dropped (approximately)
grab <- function(rx, i) unique(unlist(lapply(regmatches(txt, gregexpr(rx, txt, perl = TRUE)),
                                             function(x) sub(rx, paste0("\\", i), x, perl = TRUE))))
used <- unique(c(grab("(library|require|requireNamespace|loadNamespace)\\(\\s*[\"']?([A-Za-z][A-Za-z0-9.]*)[\"']?", 2),
                 grab("([A-Za-z][A-Za-z0-9.]*):::?[A-Za-z_.]", 1)))
source("functions/organisms.R")
used <- c(used, vapply(ORGANISMS, function(o) o$orgdb, ""))
used <- used[nzchar(vapply(used, function(p) system.file(package = p), ""))]            # installed packages only
used <- setdiff(used, rownames(installed.packages(priority = "base")))
miss <- setdiff(used, names(m$packages))
if (length(miss)) stop("MISSING from manifest.json: ", paste(miss, collapse = ", "),
                       "\n  -> add library() lines to deps.R, install them locally, re-run.") else
  cat("\nOK: all", length(used), "packages the code uses are in manifest.json\n")

bad <- names(src)[!src %in% c("CRAN", "Bioconductor", "github", "GitHub", "RSPM", "PPM", "Posit Package Manager")]
if (length(bad)) cat("\nWARNING: unusual source (may fail on Connect Cloud):\n", paste(bad, src[bad], sep = " = ", collapse = "\n "), "\n")
cat("\nNext: git add manifest.json && git commit && git push\n")
