# ==========================================================
# Salmon folder ingestion (Phase 1)
#   <root>/<sample>/quant.sf   (+ optional aux_info/meta_info.json, lib_format_counts.json, cmd_info.json,
#                                libParams/flenDist.txt, logs/salmon_quant.log, quant.genes.sf)
# Entry points: unzip_salmon() for an uploaded zip, read_salmon_dir() for the extracted folder.
# Needs the Bioconductor package 'tximport'.
# ==========================================================

# extracts a zip of Salmon output; bootstrap / equivalence-class files are skipped (large, not used here)
unzip_salmon <- function(zipfile, exdir) {
  z <- utils::unzip(zipfile, list = TRUE)
  keep <- z$Name[!grepl("(^|/)(bootstrap|__MACOSX)(/|$)|eq_classes|\\.DS_Store", z$Name)]
  if (any(grepl("(^|/)\\.\\.(/|$)", keep)) || any(grepl("^(/|[A-Za-z]:)", keep)))
    stop("The zip file contains unsafe paths.")
  if (!any(grepl("quant\\.sf(\\.gz)?$", keep))) stop("No 'quant.sf' found inside the zip file.")
  dir.create(exdir, recursive = TRUE, showWarnings = FALSE)
  utils::unzip(zipfile, files = keep, exdir = exdir)
  exdir
}

# finds every quant.sf below `dir`; the sample name is the name of its folder
find_salmon_files <- function(dir) {
  f <- list.files(dir, pattern = "^quant\\.sf(\\.gz)?$", recursive = TRUE, full.names = TRUE)
  f <- f[!grepl("(^|/)(bootstrap|__MACOSX)(/|$)", f)]
  if (!length(f)) stop("No 'quant.sf' file found below this folder.")
  nm <- sub("(_quant|\\.quant|_salmon)$", "", basename(dirname(f)))
  if (anyDuplicated(nm)) stop("Sample folder names are not unique: ", paste(unique(nm[duplicated(nm)]), collapse = ", "))
  if (length(f) < 2) stop("At least two samples are needed (found one quant.sf).")
  setNames(f, nm)
}

# reads the optional per-sample QC files; every file is optional. Returns a data frame (+ attribute 'fld' = fragment length distributions)
read_salmon_qc <- function(files) {
  # Salmon writes bare NaN / inf for some fields, which is not valid JSON: they are read as null
  rd_json <- function(p) if (file.exists(p)) tryCatch({
    txt <- paste(readLines(p, warn = FALSE), collapse = "
")
    jsonlite::fromJSON(gsub("(?<![A-Za-z\"])-?(nan|inf|infinity)(?![A-Za-z\"])", "null", txt, ignore.case = TRUE, perl = TRUE))
  }, error = function(e) NULL) else NULL
  g <- function(x, k, default = NA) { v <- if (is.list(x)) x[[k]] else NULL; if (is.null(v) || !length(v)) default else v[[1]] }
  # a QC file is looked for at its usual place first, then anywhere below the sample folder
  find1 <- function(d, rel) { f <- file.path(d, rel); if (file.exists(f)) return(f)
    h <- list.files(d, pattern = paste0("^", basename(rel), "$"), recursive = TRUE, full.names = TRUE); if (length(h)) h[1] else f }
  fld <- list()
  rows <- lapply(seq_along(files), function(i) {
    d <- dirname(files[[i]]); nm <- names(files)[i]
    mi  <- rd_json(find1(d, "aux_info/meta_info.json"))
    lf  <- rd_json(find1(d, "lib_format_counts.json"))
    ci  <- rd_json(find1(d, "cmd_info.json"))
    fl  <- find1(d, "libParams/flenDist.txt")
    flen <- if (file.exists(fl)) tryCatch(scan(fl, quiet = TRUE), error = function(e) NULL) else NULL
    if (length(flen) > 1 && sum(flen) > 0) fld[[nm]] <<- flen / sum(flen)
    lg <- find1(d, "logs/salmon_quant.log")
    nwarn <- if (file.exists(lg)) tryCatch(sum(grepl("\\[warning\\]", readLines(lg, warn = FALSE), ignore.case = TRUE)), error = function(e) NA) else NA
    opts <- if (!is.null(ci)) paste(intersect(c("gcBias", "seqBias", "posBias", "validateMappings", "allowDovetail"), names(ci)), collapse = ",") else NA
    lt <- if (!is.null(mi$library_types)) paste(mi$library_types, collapse = ",") else g(lf, "expected_format")
    data.frame(Sample = nm,
               ReadsProcessed = as.numeric(g(mi, "num_processed")),
               ReadsMapped    = as.numeric(g(mi, "num_mapped")),
               MappingRate    = { pm <- as.numeric(g(mi, "percent_mapped")); if (is.na(pm)) 100 * as.numeric(g(mi, "num_mapped")) / as.numeric(g(mi, "num_processed")) else pm },
               LibraryType    = as.character(lt),
               CompatibleFragmentRatio = as.numeric(g(lf, "compatible_fragment_ratio")),
               SalmonVersion  = as.character(g(mi, "salmon_version")),
               IndexHash      = substr(as.character(g(mi, "index_seq_hash")), 1, 8),
               Bootstraps     = as.numeric(g(mi, "num_bootstraps", 0)),
               MeanFragmentLength = if (length(flen) > 1 && sum(flen) > 0) sum((seq_along(flen) - 1) * flen) / sum(flen) else NA_real_,
               Options        = as.character(opts),
               LogWarnings    = as.numeric(nwarn),
               stringsAsFactors = FALSE)
  })
  qc <- do.call(rbind, rows)
  attr(qc, "fld") <- fld
  attr(qc, "found") <- c(meta_info = sum(!is.na(qc$ReadsProcessed)), flenDist = length(fld), samples = nrow(qc))
  qc
}

# human-readable warnings about the whole run (mixed versions / indexes / library types, low mapping rate)
salmon_qc_warnings <- function(qc) {
  w <- character(0)
  if (length(unique(stats::na.omit(qc$SalmonVersion))) > 1) w <- c(w, "Samples were quantified with different Salmon versions: consider a batch covariate.")
  if (length(unique(stats::na.omit(qc$IndexHash))) > 1) w <- c(w, "Samples were quantified against different indexes (index hash differs).")
  if (length(unique(stats::na.omit(qc$LibraryType))) > 1) w <- c(w, "Library types differ between samples: check strandedness.")
  fo <- attr(qc, "found")
  if (!is.null(fo) && fo[["meta_info"]] < fo[["samples"]])
    w <- c(w, sprintf("aux_info/meta_info.json was readable for %d of %d samples: the mapping rate is missing for the others.", fo[["meta_info"]], fo[["samples"]]))
  low <- qc$Sample[!is.na(qc$MappingRate) & qc$MappingRate < 50]
  if (length(low)) w <- c(w, paste0("Mapping rate below 50 %: ", paste(low, collapse = ", "), "."))
  if (length(unique(stats::na.omit(qc$Options))) > 1) w <- c(w, "Salmon options (gcBias / seqBias ...) differ between samples.")
  w
}

# transcript -> gene table from the OrgDb of the organism (Ensembl transcript ids; versions are removed)
tx2gene_from_orgdb <- function(tx_ids, organism) {
  db <- get_orgdb(organism)
  key <- sub("\\.[0-9]+$", "", tx_ids)
  if (!any(grepl("^(ENS[A-Z]*T[0-9]+|[A-Za-z0-9]+\\.[0-9]+[a-z]?(\\.[0-9]+)?)$", key[seq_len(min(200, length(key)))])))
    stop("The transcript ids are not Ensembl ids: please upload a transcript-to-gene table (tx2gene).")
  map <- tryCatch(suppressMessages(AnnotationDbi::select(db, keys = unique(key), keytype = "ENSEMBLTRANS", columns = "ENSEMBL")),
                  error = function(e) NULL)
  if (is.null(map) || !nrow(map)) stop("Could not map the transcripts to genes with the ", ORGANISMS[[organism]]$orgdb,
                                       " annotation: please upload a transcript-to-gene table (tx2gene).")
  map <- map[!is.na(map$ENSEMBL), , drop = FALSE]
  data.frame(TXNAME = map$ENSEMBLTRANS, GENEID = map$ENSEMBL, stringsAsFactors = FALSE)
}

# ---- GENCODE annotation (transcript -> gene id -> gene symbol) ----
# The annotation of each release is bundled with the app as a small table (transcript_id, gene_id, gene_name) in
# data/annotation/gencode_<organism>_<release>.tsv.gz, made once from the GENCODE gtf with build_gencode_annotation().
GENCODE_DIR <- file.path("data", "annotation")
gencode_file <- function(organism, release, dir = GENCODE_DIR) file.path(dir, sprintf("gencode_%s_%s.tsv.gz", organism, release))
gencode_releases <- function(organism, dir = GENCODE_DIR) {
  rx <- sprintf("^gencode_%s_(.+)\\.tsv\\.gz$", organism)
  rel <- sub(rx, "\\1", list.files(dir, pattern = rx))
  rel[order(suppressWarnings(as.numeric(sub("^M", "", rel))), decreasing = TRUE)]
}
gencode_tx2gene <- function(organism, release, dir = GENCODE_DIR) {
  f <- gencode_file(organism, release, dir)
  if (!file.exists(f)) stop("No bundled GENCODE annotation for ", organism, " release ", release, " (available: ",
                            paste(gencode_releases(organism, dir), collapse = ", "), ").")
  d <- utils::read.delim(gzfile(f), stringsAsFactors = FALSE, na.strings = "", colClasses = "character")
  names(d) <- c("TXNAME", "GENEID", "SYMBOL"); d
}

# transcript lines of a GENCODE gtf or gff3 (.gz) -> data frame TXNAME / GENEID / SYMBOL (read in chunks, small memory)
parse_gencode_gtf <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt"); on.exit(close(con))
  out <- list()
  repeat {
    x <- readLines(con, n = 200000, warn = FALSE)
    if (!length(x)) break
    x <- x[!startsWith(x, "#") & grepl("\ttranscript\t", x, fixed = TRUE)]
    if (!length(x)) next
    at <- sub("^([^\t]*\t){8}", "", x)
    get <- function(key) {                                   # gtf: key "value";   gff3: key=value;
      v <- ifelse(grepl(paste0(key, ' "'), at, fixed = TRUE), sub(paste0('.*', key, ' "([^"]+)".*'), "\\1", at), NA_character_)
      ifelse(is.na(v) & grepl(paste0(key, "="), at, fixed = TRUE), sub(paste0(".*(^|;)", key, "=([^;]*).*"), "\\2", at), v) }
    out[[length(out) + 1]] <- data.frame(TXNAME = get("transcript_id"), GENEID = get("gene_id"), SYMBOL = get("gene_name"),
                                         stringsAsFactors = FALSE)
  }
  d <- unique(do.call(rbind, out))
  if (is.null(d) || !nrow(d)) stop("No transcript lines found in the annotation file.")
  d
}

# writes the compact annotation table of a release from its gtf / gtf.gz (the 800+ MB file is read once, in chunks)
build_gencode_annotation <- function(gtf, organism, release, dir = GENCODE_DIR) {
  d <- parse_gencode_gtf(gtf)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  f <- gencode_file(organism, release, dir)
  con <- gzfile(f, "w"); on.exit(close(con))
  utils::write.table(d, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  invisible(f)
}

# gene-level counts straight from quant.genes.sf files (Salmon run with -g), no tximport needed
read_salmon_genes_sf <- function(files) {
  gf <- file.path(dirname(files), "quant.genes.sf")
  if (!all(file.exists(gf))) return(NULL)
  tabs <- lapply(gf, function(p) utils::read.delim(p, stringsAsFactors = FALSE))
  genes <- tabs[[1]]$Name
  if (!all(vapply(tabs, function(d) identical(d$Name, genes), logical(1)))) return(NULL)
  cnt <- vapply(tabs, function(d) d$NumReads, numeric(length(genes)))
  tpm <- vapply(tabs, function(d) d$TPM, numeric(length(genes)))
  dimnames(cnt) <- dimnames(tpm) <- list(genes, names(files))
  list(counts = cnt, abundance = tpm, length = NULL)
}

# Salmon is read ONCE (read_salmon_raw: transcript-level matrices + QC files); the options (genes / transcripts, annotation,
# release, tx2gene) are then applied in memory by salmon_summarise(), so changing them never reads the files again.
read_salmon_raw <- function(dir) {
  files <- find_salmon_files(dir)
  qc <- read_salmon_qc(files)
  if (!requireNamespace("tximport", quietly = TRUE)) stop("The 'tximport' package is not installed.")
  q1 <- utils::read.delim(files[[1]], stringsAsFactors = FALSE, colClasses = c("character", "NULL", "NULL", "NULL", "numeric"))
  txi <- tximport::tximport(files, type = "salmon", txOut = TRUE)
  for (k in c("counts", "abundance", "length")) colnames(txi[[k]]) <- names(files)
  list(txi = txi, qc = qc, q1 = q1, genes_sf = read_salmon_genes_sf(files), first_ids = rownames(txi$counts)[seq_len(min(300, nrow(txi$counts)))])
}

# raw: result of read_salmon_raw. tx2gene (optional data frame) has priority over the GENCODE table, then quant.genes.sf, then the OrgDb.
salmon_summarise <- function(raw, organism = "human", tx2gene = NULL, level = c("gene", "transcript"), annot = NULL, gencode_release = NULL) {
  level <- match.arg(level)
  txi0 <- raw$txi; qc <- raw$qc; q1 <- raw$q1; first_ids <- raw$first_ids
  ens <- mean(grepl("^ENS[A-Z]*T[0-9]+\\.[0-9]+$", first_ids)) > 0.5      # only Ensembl versions are stripped (worm ids contain dots)
  src <- NULL; symbol_map <- NULL; gene_full <- NULL; annot_warn <- NULL
  strip <- function(x) if (ens) sub("\\.[0-9]+$", "", x) else x
  tx_level <- function() { x <- txi0; for (k in c("counts", "abundance", "length")) rownames(x[[k]]) <- strip(rownames(x[[k]])); x }
  to_gene <- function(t2g) {
    t2g <- as.data.frame(t2g)[, 1:2]; names(t2g) <- c("TXNAME", "GENEID")
    t2g$TXNAME <- strip(as.character(t2g$TXNAME)); t2g <- t2g[!duplicated(t2g$TXNAME), ]
    x <- tx_level()
    if (!any(rownames(x$counts) %in% t2g$TXNAME)) stop("None of the transcripts of the quantification files is in the first column of the tx2gene table: use the annotation that matches the index.")
    tximport::summarizeToGene(x, t2g, ignoreTxVersion = FALSE)
  }
  if (level == "gene" && is.null(tx2gene) && (!is.null(annot) || !is.null(gencode_release))) {      # GENCODE table (TXNAME, GENEID, SYMBOL)
    share_of <- function(a) sum(q1[[2]][strip(q1[[1]]) %in% strip(a$TXNAME)]) / max(sum(q1[[2]]), 1)   # share of the reads in annotated transcripts
    rel <- "custom"
    if (is.null(annot)) {
      rels <- if (identical(gencode_release, "auto")) gencode_releases(organism) else gencode_release
      if (!length(rels)) stop("No GENCODE annotation is bundled for this organism: use the OrgDb or upload a tx2gene table.")
      best <- NULL
      for (r in rels) { a <- gencode_tx2gene(organism, r); sh <- share_of(a)
                        if (is.null(best) || sh > best$sh) best <- list(r = r, a = a, sh = sh) }
      annot <- best$a; rel <- best$r; hit <- best$sh
    } else hit <- share_of(annot)
    if (hit < 0.5) stop(sprintf("Only %.0f%% of the reads of the first sample fall in transcripts of GENCODE %s: that release does not match the index used for quantification. Add the matching release to data/annotation (see README) or upload a tx2gene table.", 100 * hit, rel))
    if (hit < 0.95) annot_warn <- sprintf("Only %.0f%% of the reads of the first sample belong to transcripts of GENCODE %s: reads of the other transcripts are not counted. The index was probably built from another release.", 100 * hit, rel)
    tx2gene <- data.frame(TXNAME = annot$TXNAME, GENEID = sub("\\.[0-9]+(_PAR_Y)?$", "\\1", annot$GENEID), stringsAsFactors = FALSE)
    sm <- unique(data.frame(g = tx2gene$GENEID, s = annot$SYMBOL, stringsAsFactors = FALSE)); sm <- sm[!is.na(sm$s) & !duplicated(sm$g), ]
    symbol_map <- setNames(sm$s, sm$g)
    gene_full <- setNames(as.character(annot$GENEID), tx2gene$GENEID); gene_full <- gene_full[!duplicated(names(gene_full))]   # ids with their version
    gc_note <- sprintf("GENCODE %s (%.0f%% of the reads in annotated transcripts)", rel, 100 * hit)
  }
  if (level == "transcript") {
    txi <- tx_level(); src <- "transcript level"
  } else if (!is.null(tx2gene)) {
    txi <- to_gene(tx2gene)
    src <- if (!is.null(symbol_map)) gc_note else "uploaded tx2gene"
  } else if (!is.null(raw$genes_sf)) {
    txi <- raw$genes_sf; src <- "quant.genes.sf"
  } else {
    txi <- to_gene(tx2gene_from_orgdb(first_ids, organism))
    src <- paste("OrgDb", ORGANISMS[[organism]]$orgdb)
  }
  counts <- as.matrix(txi$counts); colnames(counts) <- colnames(txi0$counts)
  # draft sample sheet: user fills in Condition / Batch ... in the Sample info table
  draft <- qc[, c("Sample", intersect(c("MappingRate", "ReadsProcessed", "LibraryType", "SalmonVersion"), names(qc))), drop = FALSE]
  draft <- cbind(draft[, "Sample", drop = FALSE], Condition = "unassigned", draft[, -1, drop = FALSE])
  list(counts = counts, abundance = txi$abundance, length = txi$length, qc = qc, meta = draft, symbol_map = symbol_map, gene_full = gene_full,
       id_name = if (level == "gene") "Gene" else "Transcript",
       note = sprintf("Salmon: %d samples, %d %s (%s)", ncol(counts), nrow(counts),
                      if (level == "gene") "genes" else "transcripts", src),
       warnings = c(salmon_qc_warnings(qc), annot_warn))
}

# both steps in one call (used by tests and scripts)
read_salmon_dir <- function(dir, organism = "human", tx2gene = NULL, level = c("gene", "transcript"), annot = NULL, gencode_release = NULL)
  salmon_summarise(read_salmon_raw(dir), organism, tx2gene, match.arg(level), annot, gencode_release)

# optional transcript-to-gene table: 2 columns (transcript, gene), with or without a header row; csv / tsv / txt / xlsx
read_tx2gene <- function(path, name = basename(path)) {
  ext <- tolower(tools::file_ext(name))
  d <- if (ext %in% c("xlsx", "xls")) as.data.frame(readxl::read_excel(path, col_names = FALSE))
       else utils::read.delim(path, header = FALSE, sep = if (ext == "csv") "," else "	", stringsAsFactors = FALSE, quote = "\"")
  if (ncol(d) < 2) stop("The table needs two columns: transcript id and gene id.")
  d <- d[, 1:2]; names(d) <- c("TXNAME", "GENEID")
  if (grepl("^(transcript|tx|target|name)", d$TXNAME[1], ignore.case = TRUE) && grepl("gene", d$GENEID[1], ignore.case = TRUE)) d <- d[-1, ]
  d <- d[!is.na(d$TXNAME) & nzchar(d$TXNAME) & !is.na(d$GENEID) & nzchar(d$GENEID), ]
  if (!nrow(d)) stop("The table is empty.")
  d
}
