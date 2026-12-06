# ==========================================================
# Organism registry + gene-ID helpers (Phase 1)
# One place that knows every supported species; later phases (ORA / GSEA / rrvgo) will read from it too.
# ==========================================================
ORGANISMS <- list(
  human = list(label = "Homo sapiens (human)",     orgdb = "org.Hs.eg.db", gprofiler = "hsapiens",     kegg = "hsa", genecodis = "Homo sapiens", taxid = 9606,  gencode = "49"),
  mouse = list(label = "Mus musculus (mouse)",     orgdb = "org.Mm.eg.db", gprofiler = "mmusculus",    kegg = "mmu", genecodis = "Mus musculus", taxid = 10090, gencode = "M39"),
  rat   = list(label = "Rattus norvegicus (rat)",  orgdb = "org.Rn.eg.db", gprofiler = "rnorvegicus",  kegg = "rno", genecodis = "Rattus norvegicus", taxid = 10116, gencode = NA),
  worm  = list(label = "Caenorhabditis elegans",   orgdb = "org.Ce.eg.db", gprofiler = "celegans",     kegg = "cel", genecodis = "Caenorhabditis elegans", taxid = 6239,  gencode = NA)
)

organism_choices <- function() setNames(names(ORGANISMS), vapply(ORGANISMS, function(o) o$label, character(1)))

# loads the OrgDb of an organism only when it is needed (keeps start-up and memory small)
get_orgdb <- function(organism) {
  o <- ORGANISMS[[organism]]
  if (is.null(o)) stop("Unknown organism: ", organism)
  if (!requireNamespace(o$orgdb, quietly = TRUE)) stop("The annotation package '", o$orgdb, "' is not installed.")
  getExportedValue(o$orgdb, o$orgdb)
}

# "ENSEMBL" (genes, with or without version), "ENTREZ" (integers) or "SYMBOL" (everything else)
guess_id_type <- function(ids) {
  ids <- as.character(ids); ids <- ids[!is.na(ids) & nzchar(ids)]
  if (!length(ids)) return("SYMBOL")
  ids <- sub("\\.[0-9]+$", "", utils::head(ids, 500))
  if (mean(grepl("^(ENS[A-Z]*G[0-9]{6,}|WBGene[0-9]+)$", ids)) > 0.8) return("ENSEMBL")
  if (mean(grepl("^[0-9]+$", ids)) > 0.8) return("ENTREZ")
  "SYMBOL"
}

# maps ENSEMBL / ENTREZ ids to gene symbols; ids without a symbol keep their original id
id_to_symbol <- function(ids, organism, from = guess_id_type(ids)) {
  ids <- as.character(ids)
  if (identical(from, "SYMBOL")) return(ids)
  key <- if (identical(from, "ENSEMBL")) sub("\\.[0-9]+$", "", ids) else ids
  kt  <- if (identical(from, "ENSEMBL")) "ENSEMBL" else "ENTREZID"
  db <- get_orgdb(organism)
  map <- tryCatch(suppressMessages(AnnotationDbi::select(db, keys = unique(key), keytype = kt, columns = "SYMBOL")),
                  error = function(e) NULL)
  if (is.null(map) || !nrow(map)) return(ids)
  map <- map[!is.na(map$SYMBOL) & nzchar(map$SYMBOL) & !duplicated(map[[kt]]), , drop = FALSE]
  sym <- map$SYMBOL[match(key, map[[kt]])]
  ifelse(is.na(sym), ids, sym)
}

# sums the rows that share an id (counts of duplicated symbols are added up)
aggregate_counts <- function(counts, ids) {
  ids <- as.character(ids)
  if (!anyDuplicated(ids)) { rownames(counts) <- ids; return(counts) }
  rowsum(counts, group = ids, reorder = FALSE)
}

# the OrgDb package names offered in the enrichment tab, and the registry entry that belongs to one
orgdb_choices <- function() setNames(vapply(ORGANISMS, function(o) o$orgdb, character(1)), vapply(ORGANISMS, function(o) o$label, character(1)))
orgdb_info <- function(orgdb) { for (o in ORGANISMS) if (identical(o$orgdb, orgdb)) return(o); NULL }
orgdb_to_key <- function(orgdb) { for (k in names(ORGANISMS)) if (identical(ORGANISMS[[k]]$orgdb, orgdb)) return(k); NULL }

# id type names: the app says SYMBOL / ENSEMBL / ENTREZ, AnnotationDbi says ENTREZID
id_keytype <- function(type) switch(type, ENTREZ = "ENTREZID", ENTREZID = "ENTREZID", ENSEMBL = "ENSEMBL", "SYMBOL")
# Ensembl ids lose their version (ENSG0000001.5 -> ENSG0000001); other ids are returned unchanged
strip_ids <- function(x, type) if (identical(type, "ENSEMBL")) sub("\\.[0-9]+$", "", x) else x

# label of a gene in the plots: the symbol without the Ensembl id that makes shared symbols unique ('Snord3b1 (ENSMUSG...)')
display_name <- function(x) sub(" \\(ENS[A-Z]*G[0-9]+\\)$", "", as.character(x))

# symbols of Ensembl gene ids with duplicates made unique ('Snord3b1 (ENSMUSG...)'): different genes can share a symbol and must NOT be summed
unique_symbols <- function(ids, organism, map = NULL) {
  sym <- ids_to_symbol(ids, organism, map); dup <- sym %in% sym[duplicated(sym)]
  sym[dup] <- paste0(sym[dup], " (", strip_ids(as.character(ids)[dup], "ENSEMBL"), ")")
  sym
}

# ids -> symbols: a ready-made map (names = ids, e.g. from GENCODE) first, the OrgDb for the ids it does not know
ids_to_symbol <- function(ids, organism, map = NULL) {
  ids <- as.character(ids); out <- ids; done <- rep(FALSE, length(ids))
  if (!is.null(map) && length(map)) { sym <- unname(map[strip_ids(ids, "ENSEMBL")]); done <- !is.na(sym); out[done] <- sym[done] }
  if (any(!done)) out[!done] <- tryCatch(id_to_symbol(ids[!done], organism), error = function(e) ids[!done])
  out
}
