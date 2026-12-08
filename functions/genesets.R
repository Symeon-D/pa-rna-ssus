# ==========================================================
# Gene-set sources shared by ORA (native engines) and GSEA.
# One key per source ("GO:BP", "REAC", "HALLMARK", ...). The same keys are used by the web tools (Enrichr, STRING, PANTHER,
# g:Profiler), see ORA_METHODS in ora_engines.R.
#   geneset_collection(source, orgdb, keyType, gmt)  ->  list(sets = term id -> genes, names = term id -> readable name)
# Sources: Gene Ontology (organism database), MSigDB collections (msigdbr; human / mouse natively, other species via
# orthologs), and your own GMT file ("CUSTOM").
# ==========================================================
GO_SOURCES <- c("GO:BP", "GO:MF", "GO:CC")

# key -> label and group shown in the app (the order is the order of the drop-down)
# (no "_" in a key: the result folders are named after the key and the app turns the first "_" of a folder name back into ":")
.src <- function(group, ...) { x <- c(...); data.frame(key = names(x), label = unname(x), group = group, stringsAsFactors = FALSE) }
SOURCE_INFO <- rbind(
  .src("Gene Ontology", "GO:BP" = "GO biological process", "GO:MF" = "GO molecular function", "GO:CC" = "GO cellular component",
       "GOSLIM:BP" = "GO slim biological process (PANTHER)", "GOSLIM:MF" = "GO slim molecular function (PANTHER)",
       "GOSLIM:CC" = "GO slim cellular component (PANTHER)"),
  .src("Pathways", KEGG = "KEGG pathways", REAC = "Reactome pathways", WP = "WikiPathways", PANTHERPW = "PANTHER pathways",
       BIOCARTA = "BioCarta", PID = "PID (NCI pathways)", KEGGMEDICUS = "KEGG MEDICUS pathways", CP = "Other canonical pathways (MSigDB CP)",
       BIOPLANET = "BioPlanet pathways"),
  .src("Signatures (MSigDB)", HALLMARK = "Hallmark", CGP = "Chemical & genetic perturbations", ONCOGENIC = "Oncogenic signatures",
       IMMUNESIGDB = "Immunologic signatures (ImmuneSigDB)", VAX = "Vaccine response (HIPC)",
       CPS = "Computational perturbation signatures", CGN = "Cancer gene neighborhoods", CM = "Cancer modules",
       "3CA" = "Curated Cancer Cell Atlas (3CA)", POSITIONAL = "Chromosome bands (positional)"),
  .src("Cell types", CELLTYPE = "Cell type signatures (MSigDB C8)", PANGLAO = "PanglaoDB cell markers", CELLMARKER = "CellMarker cell markers",
       AZIMUTH = "Azimuth cell types", TABULA = "Tabula Sapiens"),
  .src("Phenotypes and diseases", HP = "Human Phenotype Ontology", MGI = "MGI mammalian phenotype",
       DISEASES = "Diseases (Jensen DISEASES / Disease Ontology)", OMIM = "OMIM diseases", ORPHA = "Orphanet rare diseases",
       DISGENET = "DisGeNET diseases", GLAD4UDIS = "GLAD4U diseases"),
  .src("Localisation, complexes and domains", COMPARTMENTS = "Subcellular compartments", TISSUES = "Tissues (Jensen TISSUES / BRENDA)",
       HPA = "Human Protein Atlas", CORUM = "CORUM protein complexes", INTERPRO = "InterPro domains", PFAM = "Pfam domains",
       SMART = "SMART domains", KEYWORD = "UniProt keywords", PANTHERPC = "PANTHER protein class"),
  .src("Drugs", PHARMGKB = "PharmGKB drugs", LINCS = "LINCS perturbations", GLAD4UDRUG = "GLAD4U drugs"),
  .src("Regulation", TF = "Transcription factor targets", TFTLEGACY = "TF targets, legacy motifs (MSigDB)",
       COLLECTRI = "CollecTRI TF targets", MIRNA = "miRNA targets", MIRLEGACY = "miRNA targets, legacy motifs (MSigDB)"),
  .src("Literature", PUBMED = "PubMed publications (STRING)", GENESIGDB = "GeneSigDB published signatures",
       RUMMAGENE = "Rummagene (PubMed Central papers)"),
  .src("Your own", CUSTOM = "Your own gene sets (GMT file)"))

source_label <- function(key) { i <- match(key, SOURCE_INFO$key); ifelse(is.na(i), key, SOURCE_INFO$label[i]) }
# grouped choices for selectInput / selectizeInput: list(group = c(label = key))
source_choices <- function(keys = SOURCE_INFO$key) {
  si <- SOURCE_INFO[SOURCE_INFO$key %in% keys, , drop = FALSE]
  lapply(split(si, factor(si$group, levels = unique(si$group))), function(d) setNames(d$key, d$label))
}

# MSigDB (msigdbr): key -> collection, sub-collection (regular expression, matched against msigdbr_collections()), prefix to strip
MSIGDB_SOURCES <- list(
  HALLMARK    = list(coll = "H",  sub = NULL,           strip = "^HALLMARK_"),
  POSITIONAL  = list(coll = "C1", sub = NULL,           strip = NULL),
  REAC        = list(coll = "C2", sub = "REACTOME$",    strip = "^REACTOME_"),
  WP          = list(coll = "C2", sub = "WIKIPATHWAYS$", strip = "^WP_"),
  KEGG        = list(coll = "C2", sub = "KEGG_LEGACY$", strip = "^KEGG_"),      # the legacy KEGG sets of MSigDB (not the current KEGG)
  KEGGMEDICUS = list(coll = "C2", sub = "KEGG_MEDICUS$", strip = "^KEGG_MEDICUS_"),
  BIOCARTA    = list(coll = "C2", sub = "BIOCARTA$",    strip = "^BIOCARTA_"),
  PID         = list(coll = "C2", sub = "PID$",         strip = "^PID_"),
  CP          = list(coll = "C2", sub = "^CP$",         strip = NULL),
  CGP         = list(coll = "C2", sub = "CGP$",         strip = NULL),
  TF          = list(coll = "C3", sub = "GTRD$",        strip = NULL),
  TFTLEGACY   = list(coll = "C3", sub = "TFT_LEGACY$",  strip = NULL),
  MIRNA       = list(coll = "C3", sub = "MIRDB$",       strip = NULL),
  MIRLEGACY   = list(coll = "C3", sub = "MIR_LEGACY$",  strip = NULL),
  "3CA"       = list(coll = "C4", sub = "^3CA$",        strip = NULL),
  CGN         = list(coll = "C4", sub = "^CGN$",        strip = NULL),
  CM          = list(coll = "C4", sub = "^CM$",         strip = NULL),
  HP          = list(coll = "C5", sub = "HPO$",         strip = "^HP_"),
  ONCOGENIC   = list(coll = "C6", sub = NULL,           strip = NULL),
  IMMUNESIGDB = list(coll = "C7", sub = "IMMUNESIGDB$", strip = NULL),
  VAX         = list(coll = "C7", sub = "VAX$",         strip = NULL),
  CELLTYPE    = list(coll = "C8", sub = NULL,           strip = NULL),
  CPS         = list(coll = "C9", sub = NULL,           strip = NULL))

# sources the native engines (clusterProfiler enricher, GSEA) can build
NATIVE_SOURCES <- c(GO_SOURCES, names(MSIGDB_SOURCES), "CUSTOM")

# GMT file: name <tab> description <tab> gene <tab> gene ... (the genes must be written like the gene names of the app)
read_gmt <- function(path) {
  ln <- readLines(path, warn = FALSE, encoding = "UTF-8")
  f <- strsplit(ln[nzchar(trimws(ln))], "\t", fixed = TRUE)
  f <- f[lengths(f) >= 3]
  if (!length(f)) stop("The GMT file contains no gene sets (name, description, genes - separated by tabs).")
  sets <- lapply(f, function(x) { g <- trimws(x[-(1:2)]); unique(g[!is.na(g) & nzchar(g)]) })
  nm <- make.unique(vapply(f, `[`, "", 1))
  names(sets) <- nm
  sets <- sets[lengths(sets) > 0]
  list(sets = sets, names = setNames(names(sets), names(sets)))
}

# one MSigDB table (gene_symbol, ncbi_gene, ensembl_gene, gs_name, ...) for a species; handles old (category) and new (collection) msigdbr
msigdb_raw <- function(species, coll, sub = NULL) {
  if (!requireNamespace("msigdbr", quietly = TRUE)) stop("The package 'msigdbr' is needed for this gene-set source.")
  new_api <- "collection" %in% names(formals(msigdbr::msigdbr))
  sub_arg <- NULL
  if (!is.null(sub)) {
    cl <- tryCatch(msigdbr::msigdbr_collections(), error = function(e) NULL)
    if (is.null(cl)) stop("The collections of msigdbr could not be read.")
    cc <- if ("gs_collection" %in% names(cl)) "gs_collection" else "gs_cat"
    sc <- if ("gs_subcollection" %in% names(cl)) "gs_subcollection" else "gs_subcat"
    cand <- unique(cl[[sc]][cl[[cc]] == coll]); cand <- cand[!is.na(cand) & grepl(sub, cand)]
    if (!length(cand)) stop("This gene-set collection is not available in the installed version of msigdbr.")
    sub_arg <- cand[1]
  }
  args <- if (new_api) list(species = species, collection = coll, subcollection = sub_arg)
          else list(species = species, category = coll, subcategory = sub_arg)
  as.data.frame(do.call(msigdbr::msigdbr, args[!vapply(args, is.null, NA)]), stringsAsFactors = FALSE)
}

# keyType: "SYMBOL" | "ENSEMBL" | "ENTREZID" (the identifier of the gene names). Returns list(sets, names).
geneset_collection <- function(source, orgdb, keyType = "SYMBOL", gmt = NULL) {
  kt <- if (keyType %in% c("ENSEMBL", "ENTREZID")) keyType else "SYMBOL"
  if (source %in% GO_SOURCES) {
    pw <- build_go_pathways(orgdb, sub("GO:", "", source), kt); gid <- attr(pw, "go_ids")
    ids <- unname(gid[names(pw)])
    sets <- unclass(pw); attr(sets, "go_ids") <- NULL; names(sets) <- ids
    return(list(sets = sets, names = setNames(names(pw), ids)))
  }
  if (identical(source, "CUSTOM")) {
    if (is.null(gmt) || !file.exists(gmt)) stop("Upload a GMT file to use your own gene sets.")
    return(read_gmt(gmt))
  }
  def <- MSIGDB_SOURCES[[source]]
  if (is.null(def)) stop("The gene-set source '", source, "' is not available for this method.")
  org <- orgdb_info(orgdb); if (is.null(org)) stop("Unknown organism database: ", orgdb)
  d <- msigdb_raw(org$genecodis, def$coll, def$sub)
  col <- switch(kt, SYMBOL = "gene_symbol", ENSEMBL = "ensembl_gene", "ncbi_gene")
  if (!all(c("gs_name", col) %in% names(d))) stop("Unexpected table from msigdbr (columns missing).")
  d <- d[!is.na(d[[col]]) & nzchar(as.character(d[[col]])), c("gs_name", col), drop = FALSE]
  names(d)[2] <- "gene"; d$gene <- as.character(d$gene)
  d <- unique(d[, c("gs_name", "gene")])
  sets <- split(d$gene, d$gs_name)
  ids <- names(sets)
  nm <- if (is.null(def$strip)) ids else sub(def$strip, "", ids)
  list(sets = sets, names = setNames(gsub("_", " ", nm), ids))
}
