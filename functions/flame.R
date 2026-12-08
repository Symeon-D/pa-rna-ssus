# ==========================================================
# Flame (https://flame-enrich.org) client - REST API v1, no API key. Ported from Pro-teus.
# A workspace id returned by POST /workspace travels in the X-Flame-Workspace header; the workspace is opened in the
# browser at <server>/w/<id>. Lists = gene sets (ORA) or ranked lists (GSEA); runs = one enrichment tool x one list.
# Self-hosted servers: set the environment variable FLAME_SERVER (e.g. http://127.0.0.1:8000).
# ==========================================================
FLAME_TOOLS <- c("g:Profiler" = "gprofiler", "clusterProfiler" = "clusterprofiler", "Enrichr" = "enrichr",
                 "WebGestalt" = "webgestalt", "PANTHER" = "panther", "GeneCodis" = "genecodis",
                 "STRING" = "string", "Reactome" = "reactome")

# annotation sources each tool offers for ORA (snapshot of GET /config, Flame 3.0, refreshed 2026-12-08)
FLAME_SOURCES <- list(
  gprofiler       = c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC", "WP", "TF", "MIRNA", "CORUM", "HPA", "HP"),
  string          = c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC", "WP", "INTERPRO", "PFAM", "UNIPROT", "DO", "BTO", "HP", "PUBMED"),
  enrichr         = c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC", "WP", "PANTHER Pathways", "HP", "PANGLAO", "CELLMARKER", "AZIMUTH",
                      "TABULA", "GENESIGDB", "RUMMAGENE", "MGI", "DO", "WBP", "WBBT", "ORPHA"),
  webgestalt      = c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC", "WP", "PANTHER Pathways", "DISGENET", "OMIM", "GLAD4U_DISEASE",
                      "GLAD4U_DRUG", "HP"),
  panther         = c("GO:BP", "GO:MF", "GO:CC", "REAC", "GOSLIM:BP", "GOSLIM:MF", "GOSLIM:CC", "PANTHER Pathways", "PANTHERPC"),
  genecodis       = c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC", "WP", "PANTHER Pathways", "HP", "OMIM", "MGI", "BioPlanet",
                      "PharmGKB", "LINCS", "CollecTRI", "MIRNA"),
  clusterprofiler = c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC", "WP", "HP", "TF", "MIRNA", "HALLMARK", "BIOCARTA", "PID",
                      "CELLTYPE", "IMMUNESIGDB", "ONCOGENIC", "POSITIONAL", "CGP", "CP", "KEGG_MEDICUS", "MIR_LEGACY",
                      "TFT_LEGACY", "3CA", "CGN", "CM", "VAX", "CPS"),
  reactome        = "REAC")
FLAME_BG_TOOLS <- c("gprofiler", "string", "webgestalt", "panther", "genecodis", "clusterprofiler")   # tools that take a background list
FLAME_MAXIDS   <- c(string = 500, panther = 3000)                                                      # per-tool limit of list size
FLAME_LIMITS   <- list(maxIdsPerList = 20000, maxRankedIds = 60000)                                    # per list (GET /config -> limits)

flame_server <- function() {
  s <- trimws(Sys.getenv("FLAME_SERVER"))
  sub("/+$", "", if (nzchar(s)) s else "https://flame-enrich.org")
}
flame_link <- function(ws) paste0(flame_server(), "/w/", ws)

# gene id type of the app (SYMBOL / ENSEMBL / ENTREZ) -> idFormat of Flame (GET /config -> idFormats)
flame_idformat <- function(idt) switch(idt, ENSEMBL = "ENSG", ENTREZ = "ENTREZGENE_ACC", "USERINPUT")

fl_or <- function(x, default = "") if (is.null(x) || !length(x) || is.na(x[[1]])) default else x[[1]]

# one API call; returns the parsed JSON (lists, no simplification) or stops with a readable message
flame_req <- function(method, path, body = NULL, ws = NULL, timeout = 90) {
  url <- paste0(flame_server(), "/api/v1", path)
  hdr <- c(Accept = "application/json", `User-Agent` = "Pa-RNA-ssus (R Shiny)")
  if (!is.null(ws)) hdr[["X-Flame-Workspace"]] <- ws
  cfg <- list(httr::add_headers(.headers = hdr), httr::timeout(timeout))
  if (!is.null(body)) {
    # arrays are passed as lists (a list always becomes a JSON array, also with one element)
    js <- jsonlite::toJSON(body, auto_unbox = TRUE, digits = NA, null = "null")
    cfg <- c(cfg, list(httr::content_type_json()))
    resp <- tryCatch(do.call(httr::VERB, c(list(method, url), cfg, list(body = as.character(js)))),
                     error = function(e) stop("Could not reach Flame (", flame_server(), "): ", conditionMessage(e), call. = FALSE))
  } else {
    resp <- tryCatch(do.call(httr::VERB, c(list(method, url), cfg)),
                     error = function(e) stop("Could not reach Flame (", flame_server(), "): ", conditionMessage(e), call. = FALSE))
  }
  txt <- httr::content(resp, as = "text", encoding = "UTF-8")
  out <- if (nzchar(txt)) tryCatch(jsonlite::fromJSON(txt, simplifyVector = FALSE), error = function(e) NULL) else NULL
  st <- httr::status_code(resp)
  if (st >= 400) {
    msg <- if (is.list(out) && !is.null(out$error)) paste(unlist(out$error), collapse = " ") else substr(txt, 1, 200)
    stop(sprintf("Flame answered %d%s", st, if (nzchar(msg)) paste0(": ", msg) else ""), call. = FALSE)
  }
  out
}

# status of all runs of a workspace as a table
flame_runs <- function(ws) {
  r <- flame_req("GET", "/runs", ws = ws, timeout = 20)
  if (!length(r)) return(data.frame(Tool = character(), Method = character(), List = character(), Status = character(), Message = character(), stringsAsFactors = FALSE))
  data.frame(Tool = vapply(r, function(x) fl_or(x$tool, fl_or(x$toolKey)), ""),
             Method = vapply(r, function(x) fl_or(x$paradigm), ""),
             List = vapply(r, function(x) fl_or(x$listName), ""),
             Status = vapply(r, function(x) fl_or(x$status), ""),
             Message = vapply(r, function(x) { e <- x$error; if (is.null(e) || !length(e)) "" else paste(unlist(e), collapse = " ") }, ""),
             stringsAsFactors = FALSE)
}

# ranked list: strip ids, drop missing values, one value per id (the largest |score|), highest first
flame_prep_rank <- function(v, idt) {
  names(v) <- strip_ids(names(v), idt)
  v <- v[!is.na(v) & is.finite(v) & !is.na(names(v)) & nzchar(names(v))]
  v <- v[order(-abs(v))]; v <- v[!duplicated(names(v))]
  v[order(-v)]
}

# ---- the whole export ----
#   sets   named list of id vectors (ORA); ranks  named list of named numeric vectors (GSEA); background  id vector or NULL
#   run = FALSE only loads the lists. Returns list(ws, link, retention, lists, n_runs, notes).
flame_send <- function(sets = list(), ranks = list(), background = NULL, taxid = 9606L, idformat = "USERINPUT",
                       tools = "gprofiler", sources = "GO:BP", gsea_sources = "HALLMARK",
                       threshold = 0.05, run = TRUE, progress = function(msg) NULL) {
  notes <- character(0); note <- function(...) notes <<- c(notes, paste0(...))
  progress("Creating the workspace")
  wsi <- flame_req("POST", "/workspace")
  ws <- fl_or(wsi$id, NULL)
  if (is.null(ws)) stop("Flame did not return a workspace id.", call. = FALSE)
  rows <- list(); n_runs <- 0L

  add <- function(name, ids, scores = NULL, type) {
    lim <- if (is.null(scores)) FLAME_LIMITS$maxIdsPerList else FLAME_LIMITS$maxRankedIds
    if (length(ids) < 2) { note("'", name, "' has fewer than 2 entries: not sent."); return(NULL) }
    if (length(ids) > lim) { note(sprintf("'%s' has %d entries, more than Flame accepts (%d): not sent.", name, length(ids), lim)); return(NULL) }
    progress(paste("Loading", name))
    body <- list(name = name, organismTaxId = as.integer(taxid), idFormat = idformat, uniqueName = TRUE, ids = as.list(unname(as.character(ids))))
    if (!is.null(scores)) { body$scores <- as.list(unname(scores)); body$ranked <- TRUE }
    l <- tryCatch(flame_req("POST", "/lists", body, ws), error = function(e) { note("List '", name, "' was not accepted: ", conditionMessage(e)); NULL })
    if (!is.null(l)) rows[[length(rows) + 1]] <<- data.frame(List = fl_or(l$name, name), Type = type, Entries = fl_or(l$size, length(ids)),
                                                             stringsAsFactors = FALSE)
    l
  }
  # one /runs call per tool, so that every tool only gets the sources it offers
  start <- function(l, n, tls, srcs, paradigm, bg_id = NULL) {
    for (tk in tls) {
      s <- intersect(srcs, FLAME_SOURCES[[tk]])
      if (paradigm == "ORA" && !length(s)) { note(l$name, ": ", tk, " offers none of the chosen sources - skipped."); next }
      if (paradigm == "GSEA" && !length(s)) { note(l$name, ": no gene-set collection chosen for GSEA - skipped."); next }
      mx <- unname(FLAME_MAXIDS[tk])
      if (!is.na(mx) && n > mx) { note(sprintf("%s: %s accepts at most %d entries (%d given) - skipped.", l$name, tk, mx, n)); next }
      body <- list(listId = l$id, tools = as.list(tk), datasources = as.list(s),
                   paradigm = paradigm, threshold = threshold)
      if (!is.null(bg_id) && tk %in% FLAME_BG_TOOLS) body$perTool <- setNames(list(list(backgroundListId = bg_id)), tk)
      progress(paste("Starting", tk, "on", l$name))
      r <- tryCatch(flame_req("POST", "/runs", body, ws), error = function(e) { note(l$name, ", ", tk, ": ", conditionMessage(e)); NULL })
      if (is.null(r)) next
      n_runs <<- n_runs + length(r$created)
      for (sk in r$skipped) note(l$name, ", ", if (is.list(sk)) fl_or(sk$tool, tk) else tk, ": ",
                                 if (is.list(sk)) fl_or(sk$reason, "skipped by Flame") else as.character(sk))
    }
  }

  bg_id <- NULL
  if (length(sets) && length(background) > 1) {      # also loaded without a run: it can be picked as background in Flame
    b <- add("Background (tested genes)", background, type = "Background")
    if (!is.null(b)) bg_id <- b$id else note("No background used.")
  }
  for (nm in names(sets)) {
    l <- add(nm, sets[[nm]], type = "Gene set")
    if (run && !is.null(l)) start(l, length(sets[[nm]]), tools, sources, "ORA", bg_id)
  }
  for (nm in names(ranks)) {
    l <- add(paste0("Ranked: ", nm), names(ranks[[nm]]), scores = ranks[[nm]], type = "Ranked list (GSEA)")
    if (run && !is.null(l)) start(l, length(ranks[[nm]]), "clusterprofiler", gsea_sources, "GSEA")
  }
  list(ws = ws, link = flame_link(ws), retention = fl_or(wsi$retentionDays, 30),
       lists = if (length(rows)) do.call(rbind, rows) else data.frame(List = character(), Type = character(), Entries = integer()),
       n_runs = n_runs, notes = notes)
}
