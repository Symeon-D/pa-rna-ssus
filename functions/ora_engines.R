# ==========================================================
# Over-representation engines beyond g:Profiler / GeneCodis / clusterProfiler-GO.
# Every engine returns the table the ORA plots already read (the g:Profiler layout):
#   term_id, term_name, p_value, -log10(padj), term_size, query_size, intersection_size, effective_domain_size,
#   Fold_Enrichment, log2(Fold_Enrichment), group_name, padj, intersection
# Methods
#   clusterprofiler  GO through enrichGO (run_clusterprofiler.R); every other source through clusterProfiler::enricher
#   enrichr          Enrichr web service (no custom background; term sizes from the library download)
#   string           STRING web service (many databases; custom background through STRING identifiers)
#   panther          PANTHER web service (GO / GO slim / PANTHER pathways / Reactome / protein class)
#   webgestalt       WebGestalt: gene sets, id mapping and reference genome from its REST API, its hypergeometric test + FDR; custom background
#   reactome         Reactome Analysis Service (Reactome pathways; no custom background)
# ==========================================================
ORA_ALPHA <- 0.05

# ---- what each web service offers (checked against the services and against Flame's GET /config, Flame 3.0) ----
# GeneCodis 4: key of the app -> database value of its web form; the databases each organism has (NCBI taxid), as listed
# on genecodis.genyo.es (organism_annotations.js). HPO / OMIM / BioPlanet / PharmGKB / LINCS exist for human only.
GENECODIS_DB <- c("GO:BP" = "GO_BP", "GO:MF" = "GO_MF", "GO:CC" = "GO_CC", KEGG = "KEGG", REAC = "Reactome", WP = "WikiPathways",
                  PANTHERPW = "Panther", HP = "HPO", OMIM = "OMIM", MGI = "MGI", BIOPLANET = "BioPlanet", PHARMGKB = "PharmGKB",
                  LINCS = "LINCS", COLLECTRI = "CollecTRI")
# (miRTarBase is on the GeneCodis form, but its API returns no table for a list of genes - human and mouse tested - so it is not offered)
GENECODIS_ORG_DBS <- list(
  "9606"   = c("GO_BP", "GO_MF", "GO_CC", "KEGG", "Reactome", "WikiPathways", "Panther", "HPO", "OMIM", "MGI", "BioPlanet",
               "PharmGKB", "LINCS", "CollecTRI"),
  "10090"  = c("GO_BP", "GO_MF", "GO_CC", "KEGG", "Reactome", "WikiPathways", "Panther", "MGI", "CollecTRI"),
  "10116"  = c("GO_BP", "GO_MF", "GO_CC", "KEGG", "Reactome", "WikiPathways", "Panther", "MGI", "CollecTRI"),
  "6239"   = c("GO_BP", "GO_MF", "GO_CC", "KEGG", "Reactome", "WikiPathways", "Panther"),
  "7227"   = c("GO_BP", "GO_MF", "GO_CC", "KEGG", "Reactome", "WikiPathways", "Panther"),
  "7955"   = c("GO_BP", "GO_MF", "GO_CC", "KEGG", "Reactome", "WikiPathways", "Panther", "MGI"),
  "3702"   = c("GO_BP", "GO_MF", "GO_CC", "KEGG", "WikiPathways", "Panther"),
  "559292" = c("GO_BP", "GO_MF", "GO_CC", "KEGG", "Reactome", "WikiPathways", "Panther"))

# Enrichr: key -> regular expression of the library name (the newest year wins); c(human, mouse) when the species differ
ENRICHR_LIB <- list(
  "GO:BP" = "^GO_Biological_Process_[0-9]{4}$", "GO:MF" = "^GO_Molecular_Function_[0-9]{4}$", "GO:CC" = "^GO_Cellular_Component_[0-9]{4}$",
  KEGG = c(human = "^KEGG_[0-9]{4}(_Human)?$", mouse = "^KEGG_[0-9]{4}_Mouse$"),
  REAC = "^Reactome_(Pathways_)?[0-9]{4}$",
  WP = c(human = "^WikiPathways?_[0-9]{4}_Human$", mouse = "^WikiPathways?_[0-9]{4}_Mouse$"),
  PANTHERPW = "^Panther_[0-9]{4}$", BIOCARTA = "^BioCarta_[0-9]{4}$", HALLMARK = "^MSigDB_Hallmark_[0-9]{4}$",
  HP = "^Human_Phenotype_Ontology$", MGI = "^MGI_Mammalian_Phenotype_Level_4_[0-9]{4}$",
  DISEASES = "^Jensen_DISEASES(_Curated_[0-9]{4})?$", ORPHA = "^Orphanet_Augmented_[0-9]{4}$",
  COMPARTMENTS = "^Jensen_COMPARTMENTS$", TISSUES = "^Jensen_TISSUES$", CORUM = "^CORUM$",
  PANGLAO = "^PanglaoDB_Augmented_[0-9]{4}$", CELLMARKER = "^CellMarker_[0-9]{4}$", AZIMUTH = "^Azimuth_Cell_Types_[0-9]{4}$",
  TABULA = "^Tabula_Sapiens$", GENESIGDB = "^GeneSigDB$", RUMMAGENE = "^Rummagene_signatures$")

# STRING: key -> category of its enrichment service
STRING_CATEGORY <- c("GO:BP" = "Process", "GO:MF" = "Function", "GO:CC" = "Component", KEGG = "KEGG", REAC = "RCTM",
                     WP = "WikiPathways", HALLMARK = "Hallmark", HP = "HPO", INTERPRO = "InterPro", PFAM = "Pfam", SMART = "SMART",
                     KEYWORD = "Keyword", COMPARTMENTS = "COMPARTMENTS", TISSUES = "TISSUES", DISEASES = "DISEASES", PUBMED = "PMID")

# PANTHER: key -> annotation data set
PANTHER_ANNOT <- c("GO:BP" = "GO:0008150", "GO:MF" = "GO:0003674", "GO:CC" = "GO:0005575",
                   "GOSLIM:BP" = "ANNOT_TYPE_ID_PANTHER_GO_SLIM_BP", "GOSLIM:MF" = "ANNOT_TYPE_ID_PANTHER_GO_SLIM_MF",
                   "GOSLIM:CC" = "ANNOT_TYPE_ID_PANTHER_GO_SLIM_CC", PANTHERPW = "ANNOT_TYPE_ID_PANTHER_PATHWAY",
                   REAC = "ANNOT_TYPE_ID_REACTOME_PATHWAY", PANTHERPC = "ANNOT_TYPE_ID_PANTHER_PC")

# WebGestalt: key -> database of its gene-set API, data version 2024 (GO: the non-redundant sets, the default of WebGestalt and Flame)
WEBGESTALT_DB <- c("GO:BP" = "geneontology_Biological_Process_noRedundant", "GO:MF" = "geneontology_Molecular_Function_noRedundant",
                   "GO:CC" = "geneontology_Cellular_Component_noRedundant", KEGG = "pathway_KEGG", REAC = "pathway_Reactome",
                   WP = "pathway_WikiPathways", PANTHERPW = "pathway_Panther", DISGENET = "disease_Disgenet", OMIM = "disease_OMIM",
                   GLAD4UDIS = "disease_GLAD4U", GLAD4UDRUG = "drug_GLAD4U", HP = "phenotype_Human_Phenotype_Ontology")
# what WebGestalt has per organism (NCBI taxid), from webgestalt.org/api/summary/geneset: disease, drug and HPO sets are human only
.wg_basic <- c(GO_SOURCES, "KEGG", "REAC", "WP", "PANTHERPW")
WEBGESTALT_ORG_SRC <- list("9606" = names(WEBGESTALT_DB), "10090" = .wg_basic, "10116" = .wg_basic, "6239" = .wg_basic)
# identifier type of the app -> id type of WebGestalt
WEBGESTALT_IDTYPE <- c(SYMBOL = "genesymbol", ENSEMBL = "ensembl_gene_id", ENTREZID = "entrezgene")

# sources: the keys each method can run; bg: whether a custom background (the tested genes) is used
ORA_METHODS <- list(
  gprofiler = list(label = "g:Profiler", bg = "yes",
                   sources = c(GO_SOURCES, "KEGG", "REAC", "WP", "TF", "MIRNA", "CORUM", "HPA", "HP")),
  genecodis = list(label = "GeneCodis", bg = "yes", sources = names(GENECODIS_DB)),
  clusterprofiler = list(label = "clusterProfiler", bg = "yes", sources = NATIVE_SOURCES),
  enrichr = list(label = "Enrichr", bg = "no", sources = names(ENRICHR_LIB)),
  string = list(label = "STRING", bg = "yes", sources = names(STRING_CATEGORY)),
  panther = list(label = "PANTHER", bg = "small", sources = names(PANTHER_ANNOT)),
  webgestalt = list(label = "WebGestalt", bg = "yes", sources = names(WEBGESTALT_DB)),
  reactome = list(label = "Reactome", bg = "no", sources = "REAC"))
ORA_METHOD_CHOICES <- setNames(names(ORA_METHODS), vapply(ORA_METHODS, function(m) m$label, ""))

# does the method run this source (for this organism, when its NCBI taxid is given)?
ora_supports <- function(method, source, taxid = NULL) {
  ok <- source %in% ORA_METHODS[[method]]$sources
  if (ok && !is.null(taxid)) {
    if (identical(method, "genecodis")) ok <- unname(GENECODIS_DB[source]) %in% GENECODIS_ORG_DBS[[as.character(taxid)]]
    if (identical(method, "webgestalt")) ok <- source %in% WEBGESTALT_ORG_SRC[[as.character(taxid)]]
  }
  ok
}

fl_chr <- function(x, default = "") if (is.null(x) || !length(x) || is.na(x[[1]])) default else as.character(x[[1]])

# ---- table layout ----
ora_std_table <- function(term_id, term_name, p, padj, k, K, n, N, genes = NULL, group = "All", fold = NULL) {
  K <- as.numeric(K); k <- as.numeric(k)
  fe <- if (!is.null(fold)) as.numeric(fold) else ifelse(K > 0 & n > 0 & !is.na(N), (k / n) / (K / N), NA_real_)
  d <- data.frame(term_id = term_id, term_name = term_name, p_value = p, `-log10(padj)` = -log10(pmax(padj, 1e-300)),
                  term_size = K, query_size = n, intersection_size = k, effective_domain_size = N,
                  Fold_Enrichment = fe, `log2(Fold_Enrichment)` = log2(fe), group_name = group,
                  stringsAsFactors = FALSE, check.names = FALSE)
  d$padj <- padj
  if (!is.null(genes)) d$intersection <- genes
  d[order(d$padj, d$p_value), , drop = FALSE]
}

# significant terms only (like the other methods), size and overlap limits, top N
ora_filter <- function(d, alpha = ORA_ALPHA, min_genes = 1, min_ts = NULL, max_ts = NULL, top_n = NULL) {
  if (is.null(d) || !nrow(d)) return(NULL)
  d <- d[!is.na(d$padj) & d$padj <= alpha & d$intersection_size >= min_genes, , drop = FALSE]
  if (!is.null(min_ts)) d <- d[is.na(d$term_size) | d$term_size >= min_ts, , drop = FALSE]
  if (!is.null(max_ts)) d <- d[is.na(d$term_size) | d$term_size <= max_ts, , drop = FALSE]
  if (!is.null(top_n) && nrow(d) > top_n) d <- d[seq_len(top_n), , drop = FALSE]
  if (!nrow(d)) NULL else d
}

# ---- 1. clusterProfiler::enricher on any collection (GO keeps using enrichGO, see run_clusterprofiler) ----
run_ora_cp_sets <- function(genes, background, gc, correction = "BH", min_ts = NULL, max_ts = NULL, group = "All") {
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) stop("The package 'clusterProfiler' is needed.")
  t2g <- data.frame(term = rep(names(gc$sets), lengths(gc$sets)), gene = unlist(gc$sets, use.names = FALSE), stringsAsFactors = FALSE)
  t2n <- data.frame(term = names(gc$names), name = unname(gc$names), stringsAsFactors = FALSE)
  args <- list(gene = genes, TERM2GENE = t2g, TERM2NAME = t2n, pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = correction,
               minGSSize = if (is.null(min_ts)) 1 else min_ts, maxGSSize = if (is.null(max_ts)) 1e6 else max_ts)
  if (length(background) > 1) args$universe <- background
  x <- do.call(clusterProfiler::enricher, args)
  r <- if (is.null(x)) NULL else as.data.frame(x)
  if (is.null(r) || !nrow(r)) return(NULL)
  gr <- strsplit(r$GeneRatio, "/", fixed = TRUE); br <- strsplit(r$BgRatio, "/", fixed = TRUE)
  num <- function(l, i) as.numeric(vapply(l, `[`, "", i))
  ora_std_table(r$ID, r$Description, r$pvalue, r$p.adjust, num(gr, 1), num(br, 1), num(gr, 2), num(br, 2),
                gsub("/", ",", r$geneID, fixed = TRUE), group)
}

# ---- web helpers ----
.ora_env <- new.env()     # caches of the web libraries / answers, alive as long as the R process of the job

ora_http <- function(method, url, ..., timeout = 120) {
  host <- sub("^(https?://[^/]+).*", "\\1", url)
  fn <- if (identical(method, "POST")) httr::POST else httr::GET
  for (attempt in 1:4) {
    resp <- tryCatch(fn(url, ..., httr::timeout(timeout), httr::user_agent("Pa-RNA-ssus (R Shiny)")),
                     error = function(e) stop("Could not reach ", host, ": ", conditionMessage(e), call. = FALSE))
    if (!httr::status_code(resp) %in% c(429, 503) || attempt == 4) break
    Sys.sleep(3 * attempt)                                   # too many requests / busy: wait and ask again
  }
  if (httr::status_code(resp) >= 400) stop(sprintf("%s answered %d.", host, httr::status_code(resp)), call. = FALSE)
  httr::content(resp, as = "text", encoding = "UTF-8")
}
ora_json <- function(txt) jsonlite::fromJSON(txt, simplifyVector = FALSE)

# gene symbols of the gene ids of the app (the web tools of this file mostly want symbols)
ora_symbols <- function(genes, species_key, keyType) {
  if (identical(keyType, "SYMBOL")) return(genes)
  id_to_symbol(genes, species_key, from = if (identical(keyType, "ENTREZID")) "ENTREZ" else keyType)
}

# ---- 3. Enrichr ----
enrichr_libraries <- function() {
  if (is.null(.ora_env$enrichr_libs)) {
    j <- ora_json(ora_http("GET", "https://maayanlab.cloud/Enrichr/datasetStatistics"))
    .ora_env$enrichr_libs <- vapply(j$statistics, function(x) x$libraryName, "")
  }
  .ora_env$enrichr_libs
}
# newest library of a source (the names carry the year: GO_Biological_Process_2025 ...)
enrichr_library <- function(source, species_key, libs) {
  pat <- ENRICHR_LIB[[source]]
  if (is.null(pat)) return(NULL)
  if (length(pat) == 2) pat <- pat[[if (identical(species_key, "mouse")) "mouse" else "human"]]
  hit <- grep(pat, libs, value = TRUE)
  if (!length(hit)) return(NULL)
  yr <- suppressWarnings(as.integer(sub(".*?([0-9]{4}).*", "\\1", hit, perl = TRUE)))
  yr[is.na(yr)] <- 0L
  hit[which.max(yr)]
}
# the library as a list term -> genes (Enrichr does not report term sizes, so they come from here)
enrichr_gmt <- function(lib) {
  key <- paste0("enrichr_gmt_", lib)
  if (is.null(.ora_env[[key]])) {
    txt <- ora_http("GET", "https://maayanlab.cloud/Enrichr/geneSetLibrary", query = list(mode = "text", libraryName = lib))
    f <- strsplit(strsplit(txt, "\n", fixed = TRUE)[[1]], "\t", fixed = TRUE)
    f <- f[lengths(f) >= 2]
    sets <- lapply(f, function(x) { g <- sub(",[-0-9.eE]+$", "", x[-(1:2)]); unique(g[nzchar(g)]) })
    names(sets) <- vapply(f, `[`, "", 1)
    .ora_env[[key]] <- sets
  }
  .ora_env[[key]]
}
run_ora_enrichr <- function(genes, source, species_key, keyType, group = "All") {
  if (!species_key %in% c("human", "mouse", "rat"))
    stop("Enrichr is used for human, mouse and rat (symbols in capitals) in this app.")
  lib <- enrichr_library(source, species_key, enrichr_libraries())
  if (is.null(lib)) stop("Enrichr has no library for ", source_label(source), ".")
  sym <- unique(ora_symbols(genes, species_key, keyType))
  if (!identical(species_key, "human")) sym <- toupper(sym)
  id <- ora_json(ora_http("POST", "https://maayanlab.cloud/Enrichr/addList",
                          body = list(list = paste(sym, collapse = "\n"), description = "Pa-RNA-ssus"), encode = "multipart"))$userListId
  res <- ora_json(ora_http("GET", "https://maayanlab.cloud/Enrichr/enrich", query = list(userListId = id, backgroundType = lib)))[[lib]]
  if (!length(res)) return(NULL)
  gmt <- enrichr_gmt(lib)
  uni <- unique(unlist(gmt, use.names = FALSE))
  n <- length(intersect(sym, uni)); N <- length(uni)       # Enrichr's own background is the library itself
  term <- vapply(res, function(x) as.character(x[[2]]), "")
  go <- grepl("\\(GO:[0-9]+\\)$", term)
  tid <- ifelse(go, sub(".*\\((GO:[0-9]+)\\)$", "\\1", term), term)
  tnm <- sub(" \\(GO:[0-9]+\\)$", "", term)
  p <- vapply(res, function(x) as.numeric(x[[3]]), 0)
  padj <- vapply(res, function(x) as.numeric(x[[7]]), 0)
  k <- vapply(res, function(x) length(x[[6]]), 0L)
  K <- unname(lengths(gmt)[term])
  ig <- vapply(res, function(x) paste(unlist(x[[6]]), collapse = ","), "")
  ora_std_table(tid, tnm, p, padj, k, K, n, N, ig, group)
}

# ---- 4. STRING (categories: STRING_CATEGORY above) ----
# gene ids -> STRING identifiers (one per name)
string_ids <- function(ids, taxid, chunk = 1000) {
  ids <- unique(ids[!is.na(ids) & nzchar(ids)])
  empty <- data.frame(query = character(), id = character(), name = character(), stringsAsFactors = FALSE)
  if (!length(ids)) return(empty)
  out <- list()
  for (i in seq(1, length(ids), by = chunk)) {
    part <- ids[i:min(i + chunk - 1, length(ids))]
    j <- ora_json(ora_http("POST", "https://string-db.org/api/json/get_string_ids", encode = "form",
                           body = list(identifiers = paste(part, collapse = "\r"), species = taxid, limit = 1, caller_identity = "Pa-RNA-ssus")))
    if (!is.null(j$error)) stop("STRING: ", fl_chr(j$message, fl_chr(j$error)), call. = FALSE)
    if (length(j)) out[[length(out) + 1]] <- data.frame(query = vapply(j, function(x) fl_chr(x$queryItem), ""),
                                                        id = vapply(j, function(x) fl_chr(x$stringId), ""),
                                                        name = vapply(j, function(x) fl_chr(x$preferredName), ""), stringsAsFactors = FALSE)
    if (i + chunk <= length(ids)) Sys.sleep(1)                # STRING asks for one call per second
  }
  if (!length(out)) empty else unique(do.call(rbind, out))
}
run_ora_string <- function(genes, background, source, taxid, cache_key = "", group = "All") {
  cg <- unname(STRING_CATEGORY[source])
  if (is.na(cg)) stop("STRING has no category for ", source_label(source), ".")
  ck <- paste("string", cache_key, taxid, length(genes), length(background))   # one call serves every source of a gene set
  if (is.null(.ora_env[[ck]])) {
    q <- string_ids(genes, taxid)
    if (!nrow(q)) stop("STRING could not map any of the genes.")
    args <- list(identifiers = paste(unique(q$id), collapse = "\r"), species = taxid, caller_identity = "Pa-RNA-ssus")
    N <- NA_real_
    if (length(background) > 1) {
      b <- string_ids(background, taxid)
      if (nrow(b) > 1) { args$background_string_identifiers <- paste(unique(b$id), collapse = "\r"); N <- length(unique(b$id)) }
    }
    Sys.sleep(1)
    j <- ora_json(ora_http("POST", "https://string-db.org/api/json/enrichment", body = args, encode = "form"))
    if (!is.null(j$error)) stop("STRING: ", fl_chr(j$message, fl_chr(j$error)), call. = FALSE)
    .ora_env[[ck]] <- list(res = j, n = length(unique(q$id)), N = N)
  }
  ans <- .ora_env[[ck]]
  r <- Filter(function(x) identical(x$category, cg), ans$res)
  if (!length(r)) return(NULL)
  num <- function(f) vapply(r, function(x) as.numeric(x[[f]]), 0)
  ora_std_table(vapply(r, function(x) fl_chr(x$term), ""), vapply(r, function(x) fl_chr(x$description), ""),
                num("p_value"), num("fdr"), num("number_of_genes"), num("number_of_genes_in_background"), ans$n, ans$N,
                vapply(r, function(x) paste(unlist(x$preferredNames), collapse = ","), ""), group)
}

# ---- 5. PANTHER (GET only; the web server accepts about 7500 characters of address; data sets: PANTHER_ANNOT above) ----
run_ora_panther <- function(genes, background, source, taxid, correction = "BH", group = "All", max_url = 7500) {
  an <- unname(PANTHER_ANNOT[source])
  if (is.na(an)) stop("PANTHER has no annotation set for ", source_label(source), ".")
  corr <- if (correction == "bonferroni") "BONFERRONI" else if (correction == "none") "NONE" else "FDR"
  enc <- function(x) paste(vapply(unique(x), utils::URLencode, "", reserved = TRUE), collapse = ",")
  url <- paste0("https://www.pantherdb.org/services/oai/pantherdb/enrich/overrep?geneInputList=", enc(genes),
                "&organism=", taxid, "&annotDataSet=", utils::URLencode(an, reserved = TRUE),
                "&enrichmentTestType=FISHER&correction=", corr)
  if (nchar(url) > max_url)
    stop(sprintf("the list (%d genes) is too long for PANTHER's web service (about 1000 genes fit).", length(unique(genes))), call. = FALSE)
  if (length(background) > 1) {
    url2 <- paste0(url, "&refInputList=", enc(background), "&refOrganism=", taxid)
    if (nchar(url2) <= max_url) url <- url2
    else message("      PANTHER: the background is too long for its web service - the whole-genome reference was used.")
  }
  j <- ora_json(ora_http("GET", url))
  res <- j$results
  if (is.null(res)) stop("PANTHER: ", fl_chr(j$search$error, "no answer"), call. = FALSE)
  r <- res$result
  if (!is.null(r$term)) r <- list(r)
  r <- Filter(function(x) !is.null(x$term$id) && identical(x$plus_minus, "+"), r)      # over-represented terms only
  if (!length(r)) return(NULL)
  one <- function(v) { v <- unlist(v); if (is.null(v) || !length(v)) NA_real_ else suppressWarnings(as.numeric(v[[1]])) }
  mc <- res$reference$mapped_count; N <- one(if (is.list(mc)) mc$content else mc)
  n <- one(res$input_list$mapped_count)
  num <- function(f) vapply(r, function(x) one(x[[f]]), 0)
  ora_std_table(vapply(r, function(x) fl_chr(x$term$id), ""), vapply(r, function(x) fl_chr(x$term$label), ""),
                num("pValue"), num("fdr"), num("number_in_list"), num("number_in_reference"), n, N, NULL, group,
                fold = num("fold_enrichment"))
}

# ---- 6. WebGestalt (REST API of webgestalt.org: gene sets, id mapping, reference genome; the test is WebGestalt's own ORA) ----
WG_HOST <- "https://www.webgestalt.org"
# data version of the gene sets, id maps and reference genomes (WebGestaltR 1.0.1 sends the same); without it the server answers with an older release
WG_VERSION <- "2024"

# user ids -> Entrez ids: data.frame(user, entrez, symbol), one row per pair
wg_map <- function(ids, organism, idtype, chunk = 5000) {
  ids <- unique(ids[!is.na(ids) & nzchar(ids)])
  out <- list()
  for (i in seq(1, length(ids), by = chunk)) {
    part <- ids[i:min(i + chunk - 1, length(ids))]
    j <- ora_json(ora_http("POST", paste0(WG_HOST, "/api/idmapping"), encode = "json",
                           body = list(organism = organism, sourceType = idtype, targetType = "entrezgene", ids = as.list(part), version = WG_VERSION)))
    if (!identical(suppressWarnings(as.integer(j$status)), 0L)) stop("WebGestalt: ", fl_chr(j$message, "the ids could not be mapped"), call. = FALSE)
    m <- j$mapped
    if (length(m)) out[[length(out) + 1]] <- data.frame(user = vapply(m, function(x) fl_chr(x$sourceId), ""),
                                                        entrez = vapply(m, function(x) fl_chr(x$targetId), ""),
                                                        symbol = vapply(m, function(x) fl_chr(x$geneSymbol), ""), stringsAsFactors = FALSE)
  }
  if (!length(out)) stop("WebGestalt could not map any of the identifiers.", call. = FALSE)
  unique(do.call(rbind, out))
}

# one gene-set database of WebGestalt (Entrez ids) and the names of its sets, kept for the life of the R process
wg_geneset <- function(organism, db) {
  key <- paste("wg", organism, db)
  if (is.null(.ora_env[[key]])) {
    tsv <- function(ft) {
      txt <- ora_http("GET", paste0(WG_HOST, "/api/geneset"),
                      query = list(organism = organism, database = db, standardId = "entrezgene", fileType = ft, version = WG_VERSION))
      f <- strsplit(sub("\r$", "", strsplit(txt, "\n", fixed = TRUE)[[1]]), "\t", fixed = TRUE)
      f[lengths(f) >= 2]
    }
    g <- tsv("gmt"); g <- g[lengths(g) >= 3]
    if (!length(g)) stop("WebGestalt has no gene sets ", db, " for this organism.", call. = FALSE)
    sets <- lapply(g, function(x) unique(x[-(1:2)])); names(sets) <- vapply(g, `[`, "", 1)
    d <- tryCatch(tsv("des"), error = function(e) list())
    .ora_env[[key]] <- list(sets = sets, names = setNames(vapply(d, `[`, "", 2), vapply(d, `[`, "", 1)))
  }
  .ora_env[[key]]
}

# the genome of WebGestalt (its default reference when no background is given): Entrez ids
wg_reference <- function(organism, set = "genome") {
  key <- paste("wgref", organism, set)
  if (is.null(.ora_env[[key]]))
    .ora_env[[key]] <- unique(trimws(strsplit(ora_http("GET", paste0(WG_HOST, "/api/reference"),
                                                       query = list(organism = organism, referenceSet = set, standardId = "entrezgene", version = WG_VERSION)), "\n", fixed = TRUE)[[1]]))
  .ora_env[[key]]
}

# WebGestalt's ORA (WebGestaltR::oraEnrichment): the hypergeometric test runs on the reference genes that carry an annotation,
# sets outside min / max size (counted in that reference) are dropped, the correction runs over every remaining set
run_ora_webgestalt <- function(genes, background, source, organism, keyType, correction = "BH", min_ts = NULL, max_ts = NULL, group = "All") {
  db <- unname(WEBGESTALT_DB[source])
  if (is.na(db)) stop("WebGestalt has no gene sets for ", source_label(source), ".")
  idt <- unname(WEBGESTALT_IDTYPE[if (keyType %in% names(WEBGESTALT_IDTYPE)) keyType else "SYMBOL"])
  gm <- wg_map(genes, organism, idt)
  gs <- wg_geneset(organism, db)
  ref <- if (length(background) > 1) unique(wg_map(background, organism, idt)$entrez) else wg_reference(organism)
  ref <- intersect(ref, unique(unlist(gs$sets, use.names = FALSE)))
  sets <- lapply(gs$sets, function(s) s[s %in% ref])
  K <- lengths(sets)
  interest <- intersect(unique(gm$entrez), ref)
  n <- length(interest); N <- length(ref)
  if (n == 0) return(NULL)
  lo <- if (is.null(min_ts)) 1 else min_ts; hi <- if (is.null(max_ts)) Inf else max_ts
  idx <- which(K >= lo & K <= hi)
  if (!length(idx)) return(NULL)
  k <- vapply(sets[idx], function(s) sum(s %in% interest), 0)
  p <- stats::phyper(k - 1, K[idx], N - K[idx], n, lower.tail = FALSE)
  padj <- stats::p.adjust(p, method = correction)
  hit <- which(k >= 1)
  if (!length(hit)) return(NULL)
  u <- split(gm$user, gm$entrez)
  ig <- vapply(sets[idx][hit], function(s) paste(unique(unlist(u[intersect(s, interest)], use.names = FALSE)), collapse = ","), "")
  ids <- names(sets)[idx][hit]
  nm <- unname(gs$names[ids]); nm[is.na(nm)] <- ids[is.na(nm)]
  ora_std_table(ids, nm, p[hit], padj[hit], k[hit], K[idx][hit], n, N, unname(ig), group)
}

# ---- 7. Reactome (Analysis Service; no custom background: every entity Reactome has for the species is the universe) ----
REACTOME_API <- "https://reactome.org/AnalysisService"
run_ora_reactome <- function(genes, taxid, species_key, keyType, alpha = ORA_ALPHA, group = "All") {
  ids <- unique(genes[!is.na(genes) & nzchar(genes)])
  human <- identical(as.integer(taxid), 9606L)
  # human: the ids as they are, projected onto the (curated) human pathways. Other species: the pathways of the species (inferred from
  # the human ones); gene symbols are ambiguous between species there (mouse symbols found no significant pathway at all), Entrez ids are not
  if (!human && !identical(keyType, "ENTREZID")) {
    m <- suppressMessages(AnnotationDbi::select(get_orgdb(species_key), keys = unique(strip_ids(ids, keyType)), keytype = id_keytype(keyType),
                                                columns = "ENTREZID"))
    ids <- unique(m$ENTREZID[!is.na(m$ENTREZID)])
    if (!length(ids)) return(NULL)
  }
  q <- list(interactors = "false", pageSize = 5000, page = 1, sortBy = "ENTITIES_FDR", order = "ASC", resource = "TOTAL", pValue = 1,
            includeDisease = "true")
  if (!human) q$species <- as.character(taxid)
  txt <- tryCatch(ora_http("POST", paste0(REACTOME_API, "/identifiers/", if (human) "projection" else ""), query = q,
                           body = paste(ids, collapse = "\n"), httr::content_type("text/plain"), timeout = 300),
                  error = function(e) if (grepl("answered 404", conditionMessage(e), fixed = TRUE)) NULL else stop(e))
  if (is.null(txt)) return(NULL)                          # nothing could be mapped
  d <- ora_json(txt)
  pw <- d$pathways
  if (!is.null(pw) && !human) pw <- Filter(function(p) identical(as.character(p$species$taxId), as.character(taxid)), pw)
  if (!length(pw)) return(NULL)
  num <- function(f) vapply(pw, function(p) as.numeric(p$entities[[f]]), 0)
  fdr <- num("fdr")
  pw <- pw[which(fdr <= alpha)]                           # the genes are fetched for the significant pathways only
  if (!length(pw)) return(NULL)
  fdr <- num("fdr"); pv <- num("pValue"); tot <- num("total"); fnd <- num("found"); ratio <- num("ratio")
  stIds <- vapply(pw, function(p) as.character(p$stId), "")
  token <- utils::URLdecode(d$summary$token)
  found <- list()
  for (ch in split(stIds, ceiling(seq_along(stIds) / 200))) {
    fj <- tryCatch(ora_json(ora_http("POST", paste0(REACTOME_API, "/token/", utils::URLencode(token, reserved = TRUE), "/found/all"),
                                     query = list(resource = "TOTAL"), body = paste(ch, collapse = ","), httr::content_type("text/plain"),
                                     timeout = 300)), error = function(e) NULL)
    for (x in fj) found[[x$pathway]] <- unique(vapply(x$entities, function(e) as.character(e$id), ""))
  }
  k <- vapply(seq_along(stIds), function(i) { g <- found[[stIds[i]]]; if (length(g)) length(g) else fnd[i] }, 0)
  nf <- d$identifiersNotFound
  nf <- if (is.list(nf)) length(nf) else suppressWarnings(as.numeric(nf))
  n <- length(ids) - (if (length(nf) && !is.na(nf)) nf else 0)
  u <- tot / ratio; u <- u[is.finite(u)]
  N <- if (length(u)) round(stats::median(u)) else NA_real_      # Reactome reports ratio = pathway size / all its entities
  ig <- vapply(stIds, function(s) paste(found[[s]], collapse = ","), "")
  ora_std_table(stIds, vapply(pw, function(p) as.character(p$name), ""), pv, fdr, k, tot, n, N, unname(ig), group)
}

# ---- dispatcher ----
# ctx: orgdb, keyType, gmt, correction, min_genes, min_ts, max_ts, top_n, cache_key, gs (function source -> collection)
run_ora_engine <- function(method, genes, background, source, ctx) {
  genes <- unique(genes[!is.na(genes) & nzchar(genes)])
  key <- orgdb_to_key(ctx$orgdb); org <- orgdb_info(ctx$orgdb)
  d <- switch(method,
    clusterprofiler = run_ora_cp_sets(genes, background, ctx$gs(source), ctx$correction, ctx$min_ts, ctx$max_ts),
    enrichr = run_ora_enrichr(genes, source, key, ctx$keyType),
    string = run_ora_string(genes, background, source, org$taxid, ctx$cache_key),
    panther = run_ora_panther(genes, background, source, org$taxid, ctx$correction),
    webgestalt = run_ora_webgestalt(genes, background, source, org$gprofiler, ctx$keyType, "BH", ctx$min_ts, ctx$max_ts),
    reactome = run_ora_reactome(genes, org$taxid, key, ctx$keyType),
    stop("Unknown method: ", method))
  ora_filter(d, ORA_ALPHA, ctx$min_genes, ctx$min_ts, ctx$max_ts, ctx$top_n)
}

# csv + lollipop plot (+ rrvgo for GO sources) of one result table, in the layout of the older methods
ora_save_table <- function(GO_df, tool, label, tool_path, outfix, ont, top_n, save_df, simplify, rrvgo_organism,
                           rrvgo_threshold, show_cluster_label) {
  if (is.null(GO_df) || nrow(GO_df) == 0) { message("      ", label, ": No significant terms"); return(invisible(FALSE)) }
  if (save_df)
    utils::write.csv(GO_df, file.path(tool_path, paste0("GO_df_", tool, "_", outfix, ".csv")), row.names = FALSE)
  plot_it <- function(df, fix) tryCatch(
    GO_plot_wrapper(GO_df = df, ont = ont, save_dir = tool_path, outfix = fix, top_n = top_n, lolipop = TRUE, multi_cluster = FALSE,
                    term_size_legend = "percentage", custom_width = 18, ball_size_boost = 1, color_low = "blue",
                    color_high = "red", lolipop_linewidth = 2),
    error = function(e) message("      [PLOT SKIPPED] ", label, ": ", conditionMessage(e)))
  plot_it(GO_df, outfix)
  if (simplify && ont %in% GO_SOURCES) {
    message("      Simplifying: ", label)
    rr <- simplify_with_rrvgo(GO_df = GO_df, ont = ont, organism = rrvgo_organism, threshold = rrvgo_threshold, save_plots = TRUE,
                              output_dir = tool_path, outfix = outfix, verbose = TRUE, show_cluster_label = show_cluster_label)
    if (!is.null(rr$simplified_df) && nrow(rr$simplified_df) > 0) plot_it(rr$simplified_df, paste0("rrvgo_", outfix))
    if (save_df && !is.null(rr$full_df) && nrow(rr$full_df) > 0)
      utils::write.csv(rr$full_df, file.path(tool_path, paste0("GO_df_", tool, "_rrvgo_full_", outfix, ".csv")), row.names = FALSE)
  }
  invisible(TRUE)
}
