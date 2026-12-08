# ==========================================================
# GSEA helpers: GO gene sets from the organism database, the GSEA methods, and pure helpers
# (filter, simplification, plot data) that work on the common GSEA table of every method.
# Common table: pathway, pval, padj, ES, NES, size, leadingEdge (list of genes), go_id
# ==========================================================
if (requireNamespace("data.table", quietly = TRUE)) suppressPackageStartupMessages(library(data.table))  # run_fgsea() uses data.table syntax

# Named list GO-term -> genes (all ancestors included), for ont = "BP" | "MF" | "CC".
# id_type: the identifier the ranking uses: "SYMBOL" (default), "ENSEMBL" or "ENTREZID".
# The attribute "go_ids" maps the pathway names to their GO ids.
build_go_pathways <- function(orgdb = "org.Mm.eg.db", ont = "BP", id_type = "SYMBOL") {
  suppressPackageStartupMessages(library(orgdb, character.only = TRUE))
  db <- get(orgdb)
  kt <- if (id_type %in% c("ENSEMBL", "ENTREZID")) id_type else "SYMBOL"
  m <- AnnotationDbi::select(db, keys = AnnotationDbi::keys(db, keytype = kt), keytype = kt,
                             columns = c("GOALL", "ONTOLOGYALL"))
  m <- unique(m[!is.na(m$GOALL) & m$ONTOLOGYALL == ont, c(kt, "GOALL")])
  terms <- AnnotationDbi::select(GO.db::GO.db, keys = unique(m$GOALL), keytype = "GOID", columns = "TERM")
  nm <- setNames(terms$TERM, terms$GOID)
  sets <- split(m[[kt]], m$GOALL)
  go <- names(sets)
  names(sets) <- make.unique(unname(nm[names(sets)]))
  attr(sets, "go_ids") <- setNames(go, names(sets))
  sets
}

# genes of some GO ids (all descendants included), as the ids the ranking uses
go_set_genes <- function(orgdb, go_ids, id_type = "SYMBOL") {
  db <- get_orgdb(orgdb_to_key(orgdb))
  kt <- if (id_type %in% c("ENSEMBL", "ENTREZID")) id_type else "SYMBOL"
  m <- suppressMessages(AnnotationDbi::select(db, keys = unique(go_ids), keytype = "GOALL", columns = kt))
  split(m[[kt]], m$GOALL)
}

# ---------------------------------------------------------------------------------------------
# Methods: every method returns the same table per contrast, so filtering, simplification and all plots
# work for any of them.
# ---------------------------------------------------------------------------------------------
GSEA_METHODS <- c("fgsea" = "fgsea", "clusterProfiler GSEA" = "clusterProfiler")

# gene-set sources of GSEA: the GO ontologies keep their codes BP / MF / CC, every other source its key of genesets.R
GSEA_GO_CODES <- c("BP", "MF", "CC")
gsea_source_choices <- function() {
  ch <- source_choices(NATIVE_SOURCES)
  ch[["Gene Ontology"]] <- c("GO biological process" = "BP", "GO molecular function" = "MF", "GO cellular component" = "CC")
  ch
}
gsea_src_label <- function(code) ifelse(code %in% GSEA_GO_CODES, paste0("GO:", code), source_label(code))
gsea_method_label <- function(m) names(GSEA_METHODS)[match(m, GSEA_METHODS)]

# clusterProfiler::GSEA() result -> the common table
gsea_cp_to_common <- function(x, go_ids = NULL) {
  r <- if (is.null(x)) NULL else as.data.frame(x@result, stringsAsFactors = FALSE)
  if (is.null(r) || !nrow(r)) {
    d <- data.frame(pathway = character(), pval = numeric(), padj = numeric(), ES = numeric(), NES = numeric(),
                    size = integer(), go_id = character(), stringsAsFactors = FALSE)
    d$leadingEdge <- list(); return(d)
  }
  d <- data.frame(pathway = r$Description, pval = r$pvalue, padj = r$p.adjust, ES = r$enrichmentScore, NES = r$NES,
                  size = r$setSize, stringsAsFactors = FALSE)
  d$leadingEdge <- strsplit(r$core_enrichment, "/", fixed = TRUE)
  d$go_id <- if (is.null(go_ids)) NA_character_ else unname(go_ids[d$pathway])
  d[order(d$pval), , drop = FALSE]
}

# clusterProfiler::GSEA over a list of rankings (contrast -> named statistic); pathways = named list term -> genes
run_gsea_cp <- function(stats_list, pathways, go_ids = NULL, min_size = 10, max_size = 500, nperm = 1000,
                        seed = SEED, padj_filter = NULL, save_dir = NULL) {
  t2g <- data.frame(term = rep(names(pathways), lengths(pathways)), gene = unlist(pathways, use.names = FALSE), stringsAsFactors = FALSE)
  if (!is.null(save_dir)) dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
  out <- list()
  for (cf in names(stats_list)) {
    message("--- clusterProfiler::GSEA: ", cf, " ---")
    ranks <- stats_list[[cf]]; ranks <- ranks[is.finite(ranks) & !is.na(names(ranks))]
    ranks <- sort(ranks[!duplicated(names(ranks))], decreasing = TRUE)
    args <- list(ranks, TERM2GENE = t2g, minGSSize = min_size, maxGSSize = max_size, pvalueCutoff = 1, seed = seed, verbose = FALSE)
    fm <- names(formals(clusterProfiler::GSEA))                    # the arguments differ between clusterProfiler versions
    if ("nPerm" %in% fm) args$nPerm <- nperm
    if ("method" %in% fm) args$method <- "permute"                 # permutation p-values (the other choices are "sample" and "multilevel")
    x <- do.call(clusterProfiler::GSEA, args)
    d <- gsea_cp_to_common(x, go_ids); d$contrast <- rep(cf, nrow(d))
    if (!is.null(padj_filter)) d <- d[!is.na(d$padj) & d$padj <= padj_filter, , drop = FALSE]
    if (!is.null(save_dir)) {
      w <- d; w$leadingEdge <- vapply(w$leadingEdge, paste, "", collapse = ";")
      utils::write.csv(w, file.path(save_dir, paste0(cf, "_clusterProfiler.csv")), row.names = FALSE)
    }
    out[[cf]] <- d
  }
  out
}

# Runs the chosen methods for several ontologies; returns list(method -> ontology -> contrast -> table)
# Either `fit` (limma) or `stats_list` (named list contrast -> named ranking vector) is given.
run_fgsea_app <- function(fit = NULL, orgdb, onts = "BP", coefs = NULL, min_size = 10, max_size = 500,
                          nperm = 10000, padj_filter = NULL, seed = SEED, save_dir = NULL,
                          stats_list = NULL, id_type = "SYMBOL", methods = "fgsea", gmt = NULL) {
  out <- list()
  for (o in onts) {
    message("=== GSEA: ", gsea_src_label(o), " ===")
    if (o %in% GSEA_GO_CODES) {
      pw <- build_go_pathways(orgdb, o, id_type); gid <- attr(pw, "go_ids"); folder <- paste0("GO_", o)
    } else {                                              # MSigDB collections, your own GMT: terms are named, there are no GO ids
      gc <- geneset_collection(o, orgdb, id_type, gmt)
      pw <- gc$sets; names(pw) <- make.unique(unname(gc$names[names(pw)]))
      gid <- setNames(rep(NA_character_, length(pw)), names(pw)); folder <- o
    }
    if ("fgsea" %in% methods)
      out$fgsea[[o]] <- run_fgsea(fit, pw, coef = coefs, min_size = min_size, max_size = max_size,
                                  nperm = nperm, seed = seed, padj_filter = padj_filter, stats_list = stats_list, go_ids = gid,
                                  save_dir = if (is.null(save_dir)) NULL else file.path(save_dir, "fgsea", folder))
    if ("clusterProfiler" %in% methods) {
      if (is.null(stats_list)) stop("clusterProfiler GSEA needs the ranking statistics.")
      sl <- if (is.null(coefs)) stats_list else stats_list[coefs]
      out$clusterProfiler[[o]] <- run_gsea_cp(sl, pw, gid, min_size, max_size, min(nperm, 1000), seed, padj_filter,
                                              if (is.null(save_dir)) NULL else file.path(save_dir, "clusterProfiler", folder))
    }
  }
  out
}

# ---------------------------------------------------------------------------------------------
# Filtering, simplification and plot data (pure functions on the common table)
# ---------------------------------------------------------------------------------------------
# leading-edge size of every row (list column or ';' separated text)
gsea_le_size <- function(le) {
  if (is.list(le)) return(lengths(le))
  ifelse(is.na(le) | !nzchar(le), 0L, lengths(strsplit(le, ";", fixed = TRUE)))
}

# Filters one table. NA / blank arguments are not applied. direction: "both" | "up" (NES > 0) | "down" (NES < 0).
# top_n keeps the best terms by padj.
gsea_filter <- function(d, padj = NA, pval = NA, direction = "both", nes_min = 0, size_min = NA, size_max = NA,
                        le_min = NA, keyword = "", top_n = NA) {
  d <- as.data.frame(d); if (!nrow(d)) return(d)
  has <- function(x) !is.null(x) && length(x) == 1 && !is.na(x)
  keep <- rep(TRUE, nrow(d))
  if (has(padj)) keep <- keep & !is.na(d$padj) & d$padj <= padj
  if (has(pval)) keep <- keep & !is.na(d$pval) & d$pval <= pval
  if (identical(direction, "up")) keep <- keep & !is.na(d$NES) & d$NES > 0
  if (identical(direction, "down")) keep <- keep & !is.na(d$NES) & d$NES < 0
  if (has(nes_min) && nes_min > 0) keep <- keep & !is.na(d$NES) & abs(d$NES) >= nes_min
  if (has(size_min)) keep <- keep & d$size >= size_min
  if (has(size_max)) keep <- keep & d$size <= size_max
  if (has(le_min)) keep <- keep & gsea_le_size(d$leadingEdge) >= le_min
  if (has(keyword) && nzchar(keyword)) keep <- keep & grepl(keyword, d$pathway, ignore.case = TRUE)
  d <- d[keep, , drop = FALSE]
  if (has(top_n) && nrow(d) > top_n) d <- d[order(d$padj, d$pval)[seq_len(top_n)], , drop = FALSE]
  d
}

# pairwise Jaccard index of a list of gene vectors (rows / columns named like the list)
jaccard_matrix <- function(sets) {
  n <- length(sets); nm <- names(sets)
  if (n == 0) return(matrix(numeric(), 0, 0))
  genes <- unique(unlist(sets, use.names = FALSE))
  X <- matrix(0, n, length(genes))
  for (i in seq_len(n)) X[i, match(sets[[i]], genes)] <- 1
  inter <- X %*% t(X); sz <- rowSums(X)
  un <- outer(sz, sz, "+") - inter
  m <- ifelse(un > 0, inter / un, 0); dimnames(m) <- list(nm, nm); m
}

# Greedy redundancy removal (the rule of clusterProfiler::simplify): the terms are visited from the best score; a term
# is dropped when its similarity to a term that was kept is >= cutoff and joins the cluster of the most similar one.
# sim: symmetric named matrix; score: named vector (higher = better). Returns data.frame(id, cluster, kept).
simplify_by_sim <- function(sim, score, cutoff = 0.7) {
  ids <- rownames(sim); sc <- score[ids]; sc[is.na(sc)] <- -Inf
  kept <- character(0); cl <- setNames(rep(NA_character_, length(ids)), ids)
  for (i in order(-sc)) {
    id <- ids[i]
    if (length(kept)) { s <- sim[id, kept]; if (max(s, na.rm = TRUE) >= cutoff) { cl[id] <- kept[which.max(s)]; next } }
    kept <- c(kept, id); cl[id] <- id
  }
  data.frame(id = ids, cluster = unname(cl), kept = ids == unname(cl), stringsAsFactors = FALSE)
}

# Removes the redundant terms of one table (common table of ANY method). engine:
#   "jaccard"  - overlap of the leading-edge genes (needs nothing else, works for any gene-set source)
#   "rrvgo"    - GO semantic similarity (Wang) + rrvgo::reduceSimMatrix
#   "simplify" - GO semantic similarity (Wang) + the greedy rule of clusterProfiler::simplify
# The GO engines need go_id in the table, `ont` ("BP" / "MF" / "CC") and `orgdb` ("org.Mm.eg.db" ...).
# Adds `cluster` (the kept term that represents the row) and `kept`. Only the max_terms best terms (by padj) are processed.
gsea_simplify <- function(d, engine = "jaccard", cutoff = 0.7, ont = NULL, orgdb = NULL, max_terms = 1500) {
  d <- as.data.frame(d); d$cluster <- d$pathway; d$kept <- rep(TRUE, nrow(d))
  if (nrow(d) < 2) return(d)
  sc <- -log10(pmax(d$padj, 1e-300)); sc[is.na(sc)] <- 0
  use <- order(-sc, -abs(d$NES))[seq_len(min(nrow(d), max_terms))]
  if (identical(engine, "jaccard")) {
    le <- if (is.list(d$leadingEdge)) d$leadingEdge else strsplit(as.character(d$leadingEdge), ";", fixed = TRUE)
    sets <- setNames(le[use], d$pathway[use])
    r <- simplify_by_sim(jaccard_matrix(sets), setNames(sc[use], d$pathway[use]), cutoff)
    k <- use; m <- match(d$pathway[k], r$id)
    d$cluster[k] <- r$cluster[m]; d$kept[k] <- r$kept[m]
    return(d)
  }
  if (is.null(d$go_id) || all(is.na(d$go_id))) stop("This table has no GO ids: only the Jaccard engine can simplify it.")
  if (is.null(ont) || is.null(orgdb)) stop("The GO engines need the ontology and the organism database.")
  use <- use[!is.na(d$go_id[use])]; if (length(use) < 2) return(d)
  ids <- d$go_id[use]
  sim <- rrvgo::calculateSimMatrix(ids, orgdb = orgdb, ont = ont, method = "Wang")
  found <- intersect(ids, rownames(sim)); if (length(found) < 2) return(d)
  score <- setNames(sc[use], ids)[found]
  nm_of <- setNames(d$pathway, d$go_id)
  if (identical(engine, "rrvgo")) {
    red <- rrvgo::reduceSimMatrix(sim, score, threshold = cutoff, orgdb = orgdb)
    cluster <- unname(nm_of[red$parent]); kept <- red$go == red$parent; goid <- red$go
  } else {
    r <- simplify_by_sim(sim[found, found, drop = FALSE], score, cutoff)
    cluster <- unname(nm_of[r$cluster]); kept <- r$kept; goid <- r$id
  }
  k <- match(goid, d$go_id); d$cluster[k] <- cluster; d$kept[k] <- kept
  d
}

# running enrichment score (the curve of a GSEA plot) of one gene set over a ranking
gsea_running_score <- function(stats, set, exponent = 1) {
  stats <- sort(stats, decreasing = TRUE); hit <- names(stats) %in% set; N <- length(stats); nh <- sum(hit)
  if (nh == 0 || nh == N) return(data.frame(rank = seq_len(N), ES = 0, hit = hit, stat = unname(stats)))
  w <- abs(stats)^exponent
  step <- ifelse(hit, w / sum(w[hit]), -1 / (N - nh))
  data.frame(rank = seq_len(N), ES = cumsum(step), hit = hit, stat = unname(stats))
}

# metric of a table row for axes / colours of the plots (the signed ones carry the direction of the NES)
GSEA_METRICS <- c("Count of intersecting genes (leading edge)" = "le", "NES" = "NES", "Signed -log10(q-value = adjusted p)" = "lpadj",
                  "Signed -log10(p-value)" = "lpval", "Enrichment score (ES)" = "ES", "Gene-set size" = "size")
gsea_metric <- function(d, key) {
  sg <- sign(d$NES)
  switch(key, NES = d$NES, lpadj = sg * -log10(pmax(d$padj, 1e-300)), lpval = sg * -log10(pmax(d$pval, 1e-300)),
         ES = d$ES, le = gsea_le_size(d$leadingEdge), size = d$size, d$NES)
}
gsea_metric_label <- function(key) names(GSEA_METRICS)[match(key, GSEA_METRICS)]

# rows of the NES bar plot: the k best terms (by padj) per direction; direction = "both" | "up" | "down"
gsea_nes_data <- function(d, direction = "both", k = 10) {
  d <- as.data.frame(d); if (!nrow(d)) return(d)
  d <- d[order(d$padj, d$pval), , drop = FALSE]
  up <- d[!is.na(d$NES) & d$NES > 0, , drop = FALSE]; dn <- d[!is.na(d$NES) & d$NES < 0, , drop = FALSE]
  rbind(if (direction != "down") utils::head(up, k), if (direction != "up") utils::head(dn, k))
}

# "A vs B" / "A_vs_B" / "A - B" -> c("A", "B"); other names -> c(name, NA)
split_contrast <- function(x) {
  m <- regmatches(x, regexec("^(.+?)(?: vs\\.? |_vs_| - )(.+)$", x, perl = TRUE))
  t(vapply(seq_along(x), function(i) if (length(m[[i]]) == 3) m[[i]][2:3] else c(x[i], NA_character_), character(2)))
}

# long table of every ontology x contrast for the grouped dot plot (res = ontology -> contrast -> table)
gsea_dot_data <- function(res, onts = names(res), contrasts = NULL) {
  rows <- list()
  for (o in intersect(onts, names(res))) for (cn in names(res[[o]])) {
    if (!is.null(contrasts) && !cn %in% contrasts) next
    d <- as.data.frame(res[[o]][[cn]]); if (!nrow(d)) next
    sp <- split_contrast(cn)
    d$le_size <- gsea_le_size(d$leadingEdge)
    d$ontology <- gsea_src_label(o); d$contrast <- cn; d$numerator <- sp[1, 1]; d$denominator <- sp[1, 2]
    d$direction <- ifelse(d$NES > 0, "Activated (NES > 0)", "Suppressed (NES < 0)")
    rows[[length(rows) + 1]] <- d[, c("pathway", "pval", "padj", "ES", "NES", "size", "le_size", "ontology", "contrast", "numerator", "denominator", "direction")]
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, rows)
}

# keeps the top_n pathways (by padj) of every x / facet cell; the union of them is shown in all cells
gsea_dot_select <- function(d, xvar, facet = "none", top_n = 5) {
  cell <- if (facet %in% c("none", xvar) || !facet %in% names(d)) as.character(d[[xvar]]) else paste(d[[xvar]], d[[facet]], sep = "\t")
  keep <- unlist(lapply(split(seq_len(nrow(d)), cell), function(ix) ix[order(d$padj[ix], d$pval[ix])][seq_len(min(length(ix), top_n))]))
  top <- unique(d$pathway[keep]); d[d$pathway %in% top, , drop = FALSE]
}

# points of the Manhattan plot: pathways along the x axis, block by block (ontology), significance on y
gsea_manhattan_data <- function(res, cn, onts = names(res), y = "padj") {
  rows <- lapply(intersect(onts, names(res)), function(o) {
    d <- res[[o]][[cn]]; if (is.null(d) || !nrow(d)) return(NULL)
    d <- as.data.frame(d); d <- d[order(d$pathway), , drop = FALSE]; d$ontology <- rep(gsea_src_label(o), nrow(d))
    d$le_size <- gsea_le_size(d$leadingEdge)
    d[, c("pathway", "pval", "padj", "NES", "size", "le_size", "ontology")]
  })
  d <- do.call(rbind, rows); if (is.null(d)) return(NULL)
  d$ontology <- factor(d$ontology, levels = unique(d$ontology))
  d$x <- seq_len(nrow(d)); d$y <- -log10(pmax(d[[y]], 1e-300)); d
}

# data of the two-group comparison (mirrored dot plot, as enrichplot::dotplot2): the top_n terms of each of the two
# contrasts a and b (by padj, taken separately), drawn left (a) and right (b) of a centre line.
# xkey: "le" count of intersecting genes, "NES" (absolute), "lpadj", "lpval", "size"
gsea_dot2_data <- function(res, ont, a, b, top_n = 5, xkey = "le") {
  get <- function(cn) { d <- res[[ont]][[cn]]; if (is.null(d)) NULL else as.data.frame(d) }
  da <- get(a); db <- get(b)
  if (is.null(da) || is.null(db)) return(NULL)
  pick <- function(d) if (!nrow(d)) character() else d$pathway[order(d$padj, d$pval)][seq_len(min(nrow(d), top_n))]
  terms <- unique(c(pick(da), pick(db)))
  if (!length(terms)) return(NULL)
  side <- function(d, nm, sgn) {
    d <- d[d$pathway %in% terms, , drop = FALSE]; if (!nrow(d)) return(NULL)
    v <- abs(gsea_metric(d, xkey))
    data.frame(pathway = d$pathway, group = nm, x = sgn * v, value = v, padj = d$padj, NES = d$NES, size = d$size,
               le_size = gsea_le_size(d$leadingEdge), selected = d$pathway %in% pick(d), stringsAsFactors = FALSE)
  }
  out <- rbind(side(da, a, -1), side(db, b, 1))
  if (is.null(out)) return(NULL)
  ord <- tapply(out$x, out$pathway, sum, na.rm = TRUE)
  out$pathway <- factor(out$pathway, levels = names(sort(ord)))
  out$group <- factor(out$group, levels = c(a, b)); out
}
