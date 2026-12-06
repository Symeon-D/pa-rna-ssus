# ==========================================================
# Count-matrix readers (Phase 1): generic table, featureCounts, STAR ReadsPerGene, normalisation helpers
# All readers return list(counts = genes x samples numeric matrix, id_name = label of the gene column, note = text)
# Zeros are KEPT (Pro-teus turned zeros into NA; counts must never be changed here).
# ==========================================================

# log2 counts-per-million with a library-size scaled prior (same formula as edgeR::cpm(log = TRUE))
counts_to_logcpm <- function(counts, prior = 2) {
  counts <- as.matrix(counts)
  lib <- colSums(counts, na.rm = TRUE)
  lib[lib <= 0] <- 1
  pc <- prior * lib / mean(lib)
  out <- log2(t((t(counts) + pc) / (lib + 2 * pc)) * 1e6)
  dimnames(out) <- dimnames(counts)
  out
}

# basic sanity checks on a count matrix; returns a character vector of warnings (empty = fine)
check_counts <- function(m, integer_check = TRUE) {
  w <- character(0)
  if (anyNA(m)) w <- c(w, "The table contains missing values; they are treated as 0.")
  if (any(m < 0, na.rm = TRUE)) w <- c(w, "Negative values found: this does not look like a raw count matrix.")
  nz <- m[is.finite(m) & m > 0]
  if (integer_check && length(nz) && mean(abs(nz - round(nz)) > 1e-6) > 0.05)
    w <- c(w, "Many values are not integers: raw counts are expected (use 'Pre-normalised table' for CPM/TPM or log values; Salmon estimates are fine).")
  if (any(colSums(m, na.rm = TRUE) == 0)) w <- c(w, "At least one sample has no counts at all.")
  w
}

# turns the numeric columns of a data frame into a count matrix; non-numeric columns (gene_name, biotype...) are returned as annotation
table_to_counts <- function(d, id_col = 1L) {
  if (ncol(d) < 3) stop("The table needs a gene column and at least two sample columns.")
  ids <- trimws(as.character(d[[id_col]]))
  rest <- d[, -id_col, drop = FALSE]
  num <- lapply(rest, function(x) suppressWarnings(as.numeric(as.character(x))))
  frac <- vapply(seq_along(num), function(i) mean(!is.na(num[[i]]) | is.na(rest[[i]]) | !nzchar(as.character(rest[[i]]))), numeric(1))
  is_num <- frac >= 0.95
  if (sum(is_num) < 2) stop("Fewer than two numeric sample columns were found.")
  m <- do.call(cbind, num[is_num]); colnames(m) <- names(rest)[is_num]
  ok <- !is.na(ids) & nzchar(ids)
  m <- m[ok, , drop = FALSE]; ids <- ids[ok]
  m[is.na(m)] <- 0
  list(counts = aggregate_counts(m, ids), annot_cols = names(rest)[!is_num])
}

read_count_table <- function(path, name = basename(path), id_col = 1L) {
  d <- read_table_any(path, name)
  r <- table_to_counts(d, id_col)
  list(counts = r$counts, id_name = names(d)[id_col],
       note = if (length(r$annot_cols)) paste("Annotation columns ignored:", paste(r$annot_cols, collapse = ", ")) else "")
}

# featureCounts output: '#' comment line, then Geneid / Chr / Start / End / Strand / Length / one column per BAM
read_featurecounts <- function(path, name = basename(path)) {
  d <- utils::read.delim(path, comment.char = "#", check.names = FALSE, stringsAsFactors = FALSE)
  if (!identical(names(d)[1], "Geneid")) stop("This is not a featureCounts table (first column should be 'Geneid').")
  ann <- intersect(c("Geneid", "Chr", "Start", "End", "Strand", "Length"), names(d))
  samp <- setdiff(names(d), ann)
  if (length(samp) < 2) stop("Fewer than two sample columns found.")
  m <- as.matrix(d[, samp, drop = FALSE]); storage.mode(m) <- "numeric"
  cn <- sub("\\.(bam|sam|cram)$", "", basename(gsub("\\\\", "/", samp)), ignore.case = TRUE)
  colnames(m) <- make.unique(cn)
  m[is.na(m)] <- 0
  m <- aggregate_counts(m, d$Geneid)
  list(counts = m, id_name = "Geneid", note = "featureCounts table")
}

# STAR '<sample>ReadsPerGene.out.tab' files (columns: gene, unstranded, strand 1, strand 2). Header rows N_* are dropped.
# strand = "auto": a stranded column is used when it holds > 80 % of the unstranded reads, otherwise the unstranded one.
read_star_counts <- function(paths, names, strand = c("auto", "unstranded", "forward", "reverse")) {
  strand <- match.arg(strand)
  if (length(paths) < 2) stop("Upload at least two ReadsPerGene files (one per sample).")
  tabs <- lapply(paths, function(p) utils::read.delim(p, header = FALSE, stringsAsFactors = FALSE, check.names = FALSE))
  if (any(vapply(tabs, ncol, integer(1)) < 4)) stop("These do not look like STAR ReadsPerGene.out.tab files (4 columns expected).")
  tabs <- lapply(tabs, function(d) d[!grepl("^N_", d[[1]]), , drop = FALSE])
  tot <- Reduce(`+`, lapply(tabs, function(d) colSums(d[, 2:4], na.rm = TRUE)))
  used <- switch(strand, unstranded = 1L, forward = 2L, reverse = 3L,
                 auto = if (max(tot[2:3]) / tot[1] > 0.8) 1L + which.max(tot[2:3]) else 1L)
  lab <- c("unstranded", "forward-stranded (column 3)", "reverse-stranded (column 4)")[used]
  genes <- tabs[[1]][[1]]
  if (!all(vapply(tabs, function(d) identical(d[[1]], genes), logical(1)))) stop("The files list different genes.")
  m <- vapply(tabs, function(d) as.numeric(d[[used + 1L]]), numeric(length(genes)))
  nm <- sub("[._-]*ReadsPerGene\\.out\\.tab$", "", names)
  colnames(m) <- make.unique(nm); rownames(m) <- genes
  list(counts = m, id_name = "Gene",
       note = sprintf("STAR ReadsPerGene, counts used: %s (column sums %s)", lab, paste(format(tot, big.mark = ","), collapse = " / ")))
}

# synthetic RNA-seq data set for the demo: 3 animals x genotype x condition, 2 batches, planted differential genes
make_demo_counts <- function(seed = 1) {
  set.seed(seed)
  f <- "data/demo_proteins.csv"
  ids <- if (file.exists(f)) unique(read.csv(f, stringsAsFactors = FALSE)$Gene) else paste0("Gene", 1:1000)
  n <- length(ids)
  meta <- expand.grid(Animal_n = 1:3, Condition = c("Con", "Stress"), Genotype = c("WT", "KO"), stringsAsFactors = FALSE)
  meta$Sample <- paste(meta$Genotype, meta$Condition, meta$Animal_n, sep = "_")
  meta$Batch <- c("A", "B", "A")[meta$Animal_n]
  meta <- meta[, c("Sample", "Genotype", "Condition", "Batch")]
  base <- rnorm(n, 5, 2)                                   # log mean expression
  eff_c <- ifelse(runif(n) < 0.10, rnorm(n, 0, 1.2), 0)    # stress effect in 10 % of the genes
  eff_g <- ifelse(runif(n) < 0.08, rnorm(n, 0, 1.2), 0)    # genotype effect in 8 %
  eff_b <- rnorm(n, 0, 0.15)                               # mild batch effect
  size_f <- runif(nrow(meta), 0.7, 1.4)
  lmu <- sapply(seq_len(nrow(meta)), function(j)
    base + eff_c * (meta$Condition[j] == "Stress") + eff_g * (meta$Genotype[j] == "KO") + eff_b * (meta$Batch[j] == "B") + log(size_f[j]))
  mu <- exp(lmu)
  m <- matrix(stats::rnbinom(length(mu), mu = mu, size = 1 / (0.05 + 0.5 / sqrt(mu + 1))), nrow = n)
  dimnames(m) <- list(ids, meta$Sample)
  list(counts = m, meta = meta)
}
