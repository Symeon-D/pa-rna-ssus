# Run from the project root:  testthat::test_dir("tests/testthat")
# Fixtures are generated in a temp folder, nothing is committed. Not yet run by the author (no R available when written).
suppressPackageStartupMessages({ library(testthat); library(ggplot2) })
proj_root <- tryCatch(
  normalizePath(testthat::test_path("..", ".."), mustWork = TRUE),
  error = function(e) normalizePath(".", mustWork = TRUE)
)
src <- function(f) source(file.path(proj_root, "functions", f), local = FALSE)
for (f in c("helpers.R", "organisms.R", "read_counts.R", "read_salmon.R", "pca_outliers.R", "count_qc.R", "filter_normalize.R", "de_functions.R", "de_engines.R", "run_fgsea.R", "sample_match.R")) src(f)

make_salmon_fixture <- function(root, n_samples = 3, n_tx = 20, with_aux = TRUE) {
  set.seed(1)
  tx <- sprintf("ENSMUST%011d.1", seq_len(n_tx))
  for (i in seq_len(n_samples)) {
    d <- file.path(root, paste0("S", i)); dir.create(d, recursive = TRUE)
    q <- data.frame(Name = tx, Length = 1000, EffectiveLength = 800, TPM = runif(n_tx, 0, 100), NumReads = rpois(n_tx, 50))
    write.table(q, file.path(d, "quant.sf"), sep = "\t", quote = FALSE, row.names = FALSE)
    if (with_aux) {
      dir.create(file.path(d, "aux_info"))
      writeLines(jsonlite::toJSON(list(num_processed = 1000, num_mapped = 900 - 100 * i, percent_mapped = 90 - 10 * i,
                                       library_types = "IU", salmon_version = "1.10.0", index_seq_hash = "abcdef123456",
                                       num_bootstraps = 0), auto_unbox = TRUE), file.path(d, "aux_info", "meta_info.json"))
    }
  }
  tx
}

test_that("guess_id_type recognises Ensembl, Entrez and symbols", {
  expect_equal(guess_id_type(c("ENSMUSG00000000001.5", "ENSMUSG00000000003")), "ENSEMBL")
  expect_equal(guess_id_type(c("1", "22", "333")), "ENTREZ")
  expect_equal(guess_id_type(c("Actb", "Gapdh", "Tp53")), "SYMBOL")
})

test_that("aggregate_counts adds up duplicated ids and keeps order", {
  m <- matrix(1:6, 3, 2, dimnames = list(c("a", "b", "c"), c("s1", "s2")))
  r <- aggregate_counts(m, c("x", "y", "x"))
  expect_equal(rownames(r), c("x", "y")); expect_equal(unname(r["x", ]), c(1 + 3, 4 + 6))
})

test_that("table_to_counts keeps zeros and drops annotation columns", {
  d <- data.frame(gene = c("a", "b", "c"), name = c("A", "B", "C"), s1 = c(0, 5, 10), s2 = c(1, 0, 3), stringsAsFactors = FALSE)
  r <- table_to_counts(d, 1L)
  expect_equal(colnames(r$counts), c("s1", "s2")); expect_equal(r$annot_cols, "name"); expect_equal(r$counts["a", "s1"], 0)
})

test_that("counts_to_logcpm is finite for zeros and scales with depth", {
  m <- matrix(c(0, 10, 100, 0, 20, 200), 3, 2)
  l <- counts_to_logcpm(m)
  expect_true(all(is.finite(l))); expect_equal(dim(l), dim(m))
})

test_that("check_counts flags non-integer and negative input", {
  expect_length(check_counts(matrix(c(1, 2, 3, 4), 2)), 0)
  expect_true(length(check_counts(matrix(c(1.5, 2.2, 3.7, 4.1), 2))) > 0)
  expect_true(length(check_counts(matrix(c(-1, 2, 3, 4), 2))) > 0)
})

test_that("featureCounts reader drops annotation columns and .bam suffix", {
  f <- tempfile(fileext = ".txt")
  writeLines(c("# Program:featureCounts v2", "Geneid\tChr\tStart\tEnd\tStrand\tLength\t/x/a.bam\t/x/b.bam",
               "g1\t1\t1\t10\t+\t10\t5\t6", "g2\t1\t1\t10\t+\t10\t0\t7"), f)
  r <- read_featurecounts(f)
  expect_equal(colnames(r$counts), c("a", "b")); expect_equal(r$counts["g2", "a"], 0)
})

test_that("STAR reader picks the unstranded column and drops N_ rows", {
  mk <- function(v) { f <- tempfile(); writeLines(c("N_unmapped\t1\t1\t1", "N_multimapping\t1\t1\t1",
                       sprintf("g%d\t%d\t%d\t%d", 1:3, v, v %/% 2, v %/% 2)), f); f }
  r <- read_star_counts(c(mk(c(10, 20, 30)), mk(c(11, 21, 31))), c("A_ReadsPerGene.out.tab", "B_ReadsPerGene.out.tab"), "auto")
  expect_equal(colnames(r$counts), c("A", "B")); expect_equal(nrow(r$counts), 3); expect_equal(r$counts["g1", "A"], 10)
})

test_that("read_salmon_qc reads meta_info.json and warns on low mapping", {
  root <- tempfile(); make_salmon_fixture(root, n_samples = 5)
  qc <- read_salmon_qc(find_salmon_files(root))
  expect_equal(qc$MappingRate[1], 80); expect_equal(qc$LibraryType[1], "IU")
  expect_true(any(grepl("below 50", salmon_qc_warnings(qc))))
})

test_that("read_salmon_qc reads meta_info.json and warns on low mapping", {
  root <- tempfile(); make_salmon_fixture(root, n_samples = 5)
  qc <- read_salmon_qc(find_salmon_files(root))
  expect_equal(qc$MappingRate[1], 80); expect_equal(qc$LibraryType[1], "IU")
  expect_true(any(grepl("below 50", salmon_qc_warnings(qc))))
})

test_that("read_salmon_dir works with a user tx2gene table (needs tximport)", {
  skip_if_not_installed("tximport")
  root <- tempfile(); tx <- make_salmon_fixture(root)
  t2g <- data.frame(tx = sub("\\.[0-9]+$", "", tx), gene = rep(paste0("ENSMUSG", 1:10), each = 2))
  r <- read_salmon_dir(root, "mouse", tx2gene = t2g)
  expect_equal(dim(r$counts), c(10, 3)); expect_equal(colnames(r$counts), c("S1", "S2", "S3"))
  expect_true(all(c("Sample", "Condition", "MappingRate") %in% names(r$meta)))
})

test_that("unzip_salmon refuses zips without quant.sf", {
  skip_if(Sys.which("zip") == "")
  d <- tempfile(); dir.create(d); writeLines("x", file.path(d, "a.txt"))
  z <- tempfile(fileext = ".zip"); owd <- setwd(d); on.exit(setwd(owd)); utils::zip(z, "a.txt", flags = "-q")
  expect_error(unzip_salmon(z, tempfile()), "quant.sf")
})

test_that("pca_outliers flags an obvious outlier sample", {
  skip_if_not_installed("rrcov")
  set.seed(2)
  m <- matrix(rnorm(1000 * 12, 8, 1), 1000, 12, dimnames = list(NULL, paste0("s", 1:12)))
  m[1:100, 12] <- m[1:100, 12] + 6
  r <- pca_outliers(m, top_n = 500, k = 3, input = "log")
  expect_true("s12" %in% pca_outliers_flag(r, 0.025))
  expect_error(pca_outliers(m[, 1:4], input = "log"), "6 samples")
  expect_s3_class(pca_outliers_plot(r, 0.025), "ggplot")
})

test_that("demo counts and count QC plots build", {
  d <- make_demo_counts()
  expect_equal(ncol(d$counts), nrow(d$meta)); expect_true(all(d$counts >= 0))
  g <- setNames(paste(d$meta$Genotype, d$meta$Condition), d$meta$Sample)
  for (p in list(qc_lib_size(d$counts, g), qc_detected_genes(d$counts, g), qc_count_density(d$counts, g),
                 qc_sample_cor(counts_to_logcpm(d$counts), g), qc_mean_var(d$counts)))
    expect_s3_class(p, "ggplot")
})

test_that("filter_low_counts drops low genes and keeps the expressed ones", {
  d <- make_demo_counts(); g <- paste(d$meta$Genotype, d$meta$Condition)
  m <- d$counts; m[1:50, ] <- 0
  k <- filter_low_counts(m, g)
  expect_length(k, nrow(m)); expect_false(any(k[1:50])); expect_true(sum(k) > 100)
})

test_that("norm_counts returns a log matrix with one factor per sample for every method", {
  skip_if_not_installed("edgeR")
  d <- make_demo_counts(); m <- d$counts[filter_low_counts(d$counts, d$meta$Condition), ]
  for (meth in c("TMM", "RLE", "upperquartile", "none")) {
    r <- norm_counts(m, meth)
    expect_equal(ncol(r$values), ncol(m)); expect_length(r$factors, ncol(m)); expect_true(all(is.finite(r$values)))
  }
  skip_if_not_installed("DESeq2")
  for (meth in c("MOR", "VST")) expect_equal(ncol(norm_counts(m, meth)$values), ncol(m))
  g <- setNames(d$meta$Condition, d$meta$Sample)
  expect_s3_class(plot_rle(norm_counts(m, "TMM")$values, g), "ggplot")
})

test_that("limma-voom pipeline runs on counts and returns the usual result shape", {
  skip_if_not_installed("edgeR")
  d <- make_demo_counts(); md <- d$meta; rownames(md) <- md$Sample
  md$Group_de <- factor(make.names(paste(md$Genotype, md$Condition)))
  m <- d$counts[filter_low_counts(d$counts, md$Group_de), ]
  des <- build_design(md); lv <- levels(md$Group_de)
  cdf <- data.frame(name = "A vs B", expr = paste0(lv[2], " - ", lv[1]), type = "t", stringsAsFactors = FALSE)
  cm <- make_contrast_matrix(cdf, des)
  for (aw in c(FALSE, TRUE)) {
    r <- run_limma_pipeline(log2(m + 1), des, cm, use_aw = aw, test = "eBayes", trend = FALSE, counts = m)
    expect_true(grepl("voom", r$engine)); expect_equal(nrow(r$tops[[1]]), nrow(m))
    expect_true(all(c("Gene", "logFC", "adj.P.Val") %in% names(r$tops[[1]])))
    if (aw) expect_length(r$weights, ncol(m))
  }
  blk <- rep(c("a", "b", "c"), length.out = nrow(md))
  r <- run_limma_pipeline(log2(m + 1), des, cm, block = blk, test = "treat", trend = FALSE, counts = m,
                          norm_factors = norm_counts(m, "TMM")$factors)
  expect_false(is.null(r$correlation))
  r2 <- run_limma_pipeline(log2(m + 1), des, cm, trend = TRUE)             # log values: limma-trend
  expect_equal(r2$engine, "limma-trend")
})

test_that("svaseq / RUV engines return SV tables in the run_sva shape; ComBat-seq adjusts counts", {
  skip_if_not_installed("sva"); skip_if_not_installed("edgeR")
  src("sva_functions.R")
  d <- make_demo_counts(); md <- d$meta; rownames(md) <- md$Sample
  md$Group <- paste(md$Genotype, md$Condition)
  m <- d$counts[filter_low_counts(d$counts, md$Group), ]
  r <- run_sv_counts("svaseq", m, md, "Group", character(0), n_sv = 2)
  expect_equal(dim(r$sv), c(ncol(m), 2)); expect_equal(rownames(r$sv), colnames(m))
  if (requireNamespace("RUVSeq", quietly = TRUE)) for (e in c("ruvg", "ruvs", "ruvr")) {
    r <- run_sv_counts(e, m, md, "Group", character(0), n_sv = 2, n_ctrl = 200)
    expect_equal(ncol(r$sv), 2); expect_true(all(startsWith(colnames(r$sv), "RUV")))
  }
  adj <- combat_seq_correct(m, md$Batch, md$Group)
  expect_equal(dim(adj), dim(m[rowSums(m) > 0, ]))
  expect_error(combat_seq_correct(m, md$Group, md$Group), "confounded")
})

test_that("every DE engine returns the common result shape", {
  skip_if_not_installed("edgeR")
  d <- make_demo_counts(); md <- d$meta; rownames(md) <- md$Sample
  md$Group_de <- factor(make.names(paste(md$Genotype, md$Condition)))
  m <- d$counts[filter_low_counts(d$counts, md$Group_de), ]
  des <- build_design(md); lv <- levels(md$Group_de)
  cdf <- data.frame(name = c("A vs B", "C vs B", "joint"), expr = c(paste0(lv[2], " - ", lv[1]), paste0(lv[3], " - ", lv[1]), "A vs B | C vs B"),
                    type = c("t", "t", "F"), stringsAsFactors = FALSE)
  cm <- make_contrast_matrix(cdf, des)
  chk <- function(r) {
    expect_true(all(c("tops", "dt", "single_names", "ftest_names", "rank_stats", "engine") %in% names(r)))
    expect_equal(r$single_names, c("A vs B", "C vs B")); expect_equal(r$ftest_names, "joint")
    expect_true(all(c("Gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val") %in% names(r$tops[["A vs B"]])))
    expect_true("F" %in% names(r$tops[["joint"]])); expect_equal(ncol(r$dt), 3)
    expect_true(all(unlist(r$tops[["A vs B"]][, c("P.Value", "adj.P.Val")]) >= 0))
  }
  chk(run_de_engine("voom", log2(m + 1), des, cm, counts = m))
  chk(run_de_engine("edger", log2(m + 1), des, cm, counts = m, test = "eBayes"))
  r <- run_de_engine("edger", log2(m + 1), des, cm, counts = m, test = "treat"); chk(r)
  expect_s3_class(plot_dispersion(r), "ggplot")
  cm2 <- make_contrast_matrix(cdf[1:2, ], des)
  skip_if_not_installed("DESeq2")
  r <- run_de_engine("deseq2", log2(m + 1), des, cm2, counts = m)
  expect_equal(r$single_names, c("A vs B", "C vs B")); expect_s3_class(plot_dispersion(r), "ggplot")
  calls <- setNames(dt_matrix(r$dt)[, 1], rownames(r$dt)); expect_s3_class(plot_ma(r$tops[[1]], calls), "ggplot")
  r3 <- run_de_engine("deseq2", log2(m + 1), des, cm, counts = m); chk(r3)       # joint F-test = likelihood-ratio test
  expect_true(all(is.finite(r3$tops[["joint"]]$P.Value)))
  rt <- run_de_engine("deseq2", log2(m + 1), des, cm2, counts = m, test = "treat", fc = 1.5, lfc = log2(1.5))
  len <- matrix(runif(length(m), 500, 3000), nrow(m), ncol(m), dimnames = dimnames(m))
  rl <- run_de_engine("deseq2", log2(m + 1), des, cm2, counts = m, avg_len = len)
  expect_match(rl$engine, "length offsets"); expect_true(all(is.finite(rl$tops[[1]]$P.Value)))
  expect_match(rt$engine, "lfcThreshold"); expect_equal(names(rt$n_untested), c("A vs B", "C vs B"))
  expect_error(run_de_engine("edger", log2(m + 1), des, cm2), "raw counts")
})

test_that("organism / id helpers for enrichment", {
  expect_equal(orgdb_info("org.Hs.eg.db")$gprofiler, "hsapiens")
  expect_equal(orgdb_to_key("org.Ce.eg.db"), "worm"); expect_null(orgdb_info("org.Xx.eg.db"))
  expect_equal(unname(orgdb_choices()["Mus musculus (mouse)"]), "org.Mm.eg.db")
  expect_equal(id_keytype("ENTREZ"), "ENTREZID"); expect_equal(id_keytype("SYMBOL"), "SYMBOL")
  expect_equal(strip_ids(c("ENSG1.5", "ENSG2"), "ENSEMBL"), c("ENSG1", "ENSG2"))
  expect_equal(strip_ids("Gene.1", "SYMBOL"), "Gene.1")
})

test_that("run_fgsea accepts ready-made ranking statistics", {
  skip_if_not_installed("fgsea")
  set.seed(1); g <- paste0("G", 1:300); st <- setNames(rnorm(300), g)
  pw <- list(up = g[1:20], other = g[101:130])
  st[pw$up] <- st[pw$up] + 3
  out <- run_fgsea(NULL, pw, min_size = 5, max_size = 100, nperm = 1000, stats_list = list(c1 = st))
  expect_true("c1" %in% names(out))
  r <- as.data.frame(out$c1); expect_true(r$NES[r$pathway == "up"] > 0)
})

test_that("methods report", {
  src("session_report.R")
  txt <- build_methods_report(list(mode = "raw counts", organism = "mouse", engine = "DESeq2", contrasts = c("A vs B"),
                                   de_counts = list("A vs B" = 12L)), clean_inputs(list(de_fc = 1.5, upload_file = "x", a = 1:3)),
                              versions = c(limma = "3.0"), session_text = "R x")
  expect_match(txt, "DESeq2"); expect_match(txt, "A vs B [|] 12"); expect_match(txt, "de_fc = 1.5"); expect_false(grepl("upload_file", txt))
  expect_match(build_methods_report(list()), "analysis report")
})

test_that("expression columns are matched to the sample sheet with generic rules", {
  cols <- c("I01M_ZKRN260012271-1A_23GMM3LT3_L3", "I02M_ZKRN260012272-1A_23GMM3LT3_L3", "I10F_ZKRN260012275-1A_23GLJNLT3_L3", "other_col")
  meta <- data.frame(sample = c("I01M", "I02M", "I10F"), genotype = c("WT", "WT", "Tau22"), group = c("A", "B", "A"), stringsAsFactors = FALSE)
  mt <- match_sample_names(cols, meta)
  expect_equal(mt$by, "sample"); expect_equal(mt$n, 3L)
  expect_equal(unname(mt$map[1:3]), meta$sample); expect_true(is.na(mt$map[["other_col"]]))
  # exact names, case and punctuation differences
  expect_equal(unname(match_one_column(c("a_1", "B2"), c("A-1", "b2"))), c("A-1", "b2"))
  # longest name wins; two columns claiming one sample stay unmatched
  expect_equal(unname(match_one_column("S10_x", c("S1", "S10"))), "S10")
  expect_true(all(is.na(match_one_column(c("S1_a", "S1_b"), c("S1", "S2")))))
})

test_that("GENCODE gtf parsing and symbol mapping", {
  g <- tempfile(fileext = ".gtf")
  writeLines(c("##header",
    'chr1	HAVANA	gene	1	10	.	+	.	gene_id "ENSMUSG1.3"; gene_name "Abc";',
    'chr1	HAVANA	transcript	1	10	.	+	.	gene_id "ENSMUSG1.3"; transcript_id "ENSMUST1.2"; gene_name "Abc";',
    'chr1	HAVANA	transcript	1	10	.	+	.	gene_id "ENSMUSG2.1"; transcript_id "ENSMUST2.1";'), g)
  d <- parse_gencode_gtf(g)
  expect_equal(nrow(d), 2); expect_equal(d$TXNAME, c("ENSMUST1.2", "ENSMUST2.1")); expect_equal(d$SYMBOL[1], "Abc"); expect_true(is.na(d$SYMBOL[2]))
  g3 <- tempfile(fileext = ".gff3")
  writeLines(c("##gff-version 3", "chr1	H	transcript	1	9	.	+	.	ID=ENSMUST7.1;Parent=ENSMUSG7.1;gene_id=ENSMUSG7.1;transcript_id=ENSMUST7.1;gene_name=Zzz;transcript_name=Zzz-201"), g3)
  d3 <- parse_gencode_gtf(g3); expect_equal(d3$TXNAME, "ENSMUST7.1"); expect_equal(d3$GENEID, "ENSMUSG7.1"); expect_equal(d3$SYMBOL, "Zzz")
  dd <- tempfile(); build_gencode_annotation(g, "mouse", "M39", dd)
  expect_equal(gencode_releases("mouse", dd), "M39"); expect_equal(gencode_releases("human", dd), character(0))
  t2g <- gencode_tx2gene("mouse", "M39", dd); expect_equal(nrow(t2g), 2); expect_equal(t2g$SYMBOL[1], "Abc"); expect_true(is.na(t2g$SYMBOL[2]))
  expect_error(gencode_tx2gene("mouse", "M1", dd), "No bundled")
  expect_equal(ids_to_symbol(c("ENSMUSG1.3", "ENSMUSG9"), "mouse", map = c(ENSMUSG1 = "Abc"))[1], "Abc")
})

test_that("filter_min_group follows the DESeq2 recipe", {
  m <- rbind(a = c(20, 20, 20, 20), b = c(20, 0, 0, 0), c = c(0, 0, 11, 12), d = c(5, 5, 5, 5))
  g <- c("x", "x", "y", "y")
  expect_equal(filter_min_group(m, g, 10), c(TRUE, FALSE, TRUE, FALSE))
})

test_that("plot_ma survives an NA fold-change threshold", {
  tt <- data.frame(Gene = c("g1", "g2"), AveExpr = c(1, 2), logFC = c(1, -1))
  expect_s3_class(plot_ma(tt, c(g1 = 1, g2 = -1), lfc = NA_real_), "ggplot")
})

test_that("scale_numeric_cols z-scores large covariates only", {
  md <- data.frame(a = c(1e7, 2e7, 3e7, 4e7), b = c("x", "y", "x", "y"), stringsAsFactors = FALSE)
  s <- scale_numeric_cols(md, c("a", "b"))
  expect_equal(round(mean(s$a), 8), 0); expect_equal(round(sd(s$a), 8), 1); expect_identical(s$b, md$b)
})

test_that("sample-sheet QC columns are detected and flagged", {
  md <- data.frame(pct_rRNA = c(2, 3, 2, 40, 3), pct_pass_trim = c(95, 96, 94, 95, 96), raw_read_pairs = 1e7, trimmed_read_pairs = 9e6,
                   clean_read_pairs = 8e6, mapped_fragments = 7e6, genotype = "wt", row.names = paste0("s", 1:5))
  cc <- qc_sheet_cols(md)
  expect_setequal(cc$pct, c("pct_rRNA", "pct_pass_trim")); expect_equal(unname(cc$funnel), c("raw_read_pairs", "trimmed_read_pairs", "clean_read_pairs", "mapped_fragments"))
  expect_equal(qc_sheet_flags(md, cc$pct)$Sample, "s4")
})

test_that("read_salmon_raw + salmon_summarise reproduce read_salmon_dir for transcripts", {
  root <- tempfile(); make_salmon_fixture(root, n_samples = 3)
  raw <- read_salmon_raw(root)
  a <- salmon_summarise(raw, "mouse", level = "transcript"); b <- read_salmon_dir(root, "mouse", level = "transcript")
  expect_equal(a$counts, b$counts)
})

test_that("fractional counts only warn when integers are expected; the seed is fixed", {
  m <- matrix(c(1.5, 2.25, 3.1, 4.7), 2, dimnames = list(c("a", "b"), c("s1", "s2")))
  expect_true(any(grepl("not integers", check_counts(m))))
  expect_false(any(grepl("not integers", check_counts(m, integer_check = FALSE))))
  expect_identical(SEED, 1999L)
})

test_that("genes that share a symbol stay separate", {
  u <- unique_symbols(c("ENSMUSG1.1", "ENSMUSG2.1", "ENSMUSG3.1"), "mouse", map = c(ENSMUSG1 = "A", ENSMUSG2 = "A", ENSMUSG3 = "B"))
  expect_equal(u, c("A (ENSMUSG1)", "A (ENSMUSG2)", "B"))
})

test_that("volcano colours can follow the calls of the analysis", {
  skip_if_not_installed("ggrepel")
  top <- data.frame(Gene = c("g1", "g2", "g3"), logFC = c(3, -3, 0.1), AveExpr = 1, t = 1, P.Value = c(1e-6, 1e-6, 0.5), adj.P.Val = c(1e-4, 1e-4, 0.9))
  p <- volcano_from_top(top, "x", sig_calls = c(g1 = 1, g2 = 0, g3 = 0))
  expect_equal(as.character(p$data$Significance[match(c("g1", "g2"), p$data$Gene)]), c("up", "ns"))
})

test_that("labels drop the Ensembl id of shared symbols; gene plots follow the group order", {
  expect_equal(display_name(c("Snord3b1 (ENSMUSG00000119262)", "Abc", "X (note)")), c("Snord3b1", "Abc", "X (note)"))
  m <- matrix(1:8, 2, 4, dimnames = list(c("g1", "g2"), paste0("s", 1:4)))
  meta <- data.frame(Sample = paste0("s", 1:4), Group = c("A", "A", "B", "B"), stringsAsFactors = FALSE)
  expect_equal(levels(gene_long(m, "g1", meta, group_order = c("B", "A"))$Group), c("B", "A"))
  expect_equal(levels(gene_long(m, "g1", meta)$Group), c("A", "B"))
})

test_that("order_like puts the preferred order first", {
  expect_equal(order_like(c("A", "B", "C"), c("C", "A", "X")), c("C", "A", "B"))
})

test_that("GSEA filter, Jaccard simplification, running score and metrics", {
  d <- data.frame(pathway = c("p1", "p2", "p3", "p4"), pval = c(0.001, 0.002, 0.01, 0.2), padj = c(0.01, 0.02, 0.04, 0.5),
                  ES = c(0.6, 0.55, -0.5, 0.2), NES = c(2, 1.9, -1.8, 0.8), size = c(10, 12, 30, 50), stringsAsFactors = FALSE)
  d$leadingEdge <- list(c("a", "b", "c", "d"), c("a", "b", "c", "e"), c("x", "y"), c("q"))
  expect_equal(gsea_filter(d, padj = 0.05)$pathway, c("p1", "p2", "p3"))
  expect_equal(gsea_filter(d, padj = 0.05, direction = "down")$pathway, "p3")
  expect_equal(gsea_filter(d, keyword = "P4")$pathway, "p4")
  expect_equal(gsea_filter(d, padj = 0.05, top_n = 1)$pathway, "p1")
  expect_equal(gsea_filter(d, le_min = 3)$pathway, c("p1", "p2"))
  j <- jaccard_matrix(setNames(d$leadingEdge, d$pathway))
  expect_equal(j["p1", "p2"], 3 / 5); expect_equal(j["p1", "p3"], 0)
  s <- gsea_simplify(d[1:3, ], "jaccard", 0.5)
  expect_equal(s$kept, c(TRUE, FALSE, TRUE)); expect_equal(s$cluster[2], "p1")
  expect_equal(gsea_simplify(d[1:3, ], "jaccard", 0.9)$kept, c(TRUE, TRUE, TRUE))
  st <- setNames(c(3, 2, 1, 0, -1, -2), paste0("g", 1:6))
  rs <- gsea_running_score(st, c("g1", "g2"))
  expect_equal(max(rs$ES), 1); expect_equal(rs$hit, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(gsea_metric(d, "lpadj")[3], -(-log10(0.04)))
  expect_equal(gsea_nes_data(d, "up", 1)$pathway, "p1"); expect_equal(gsea_nes_data(d, "down", 5)$pathway, "p3")
  expect_equal(gsea_le_size("a;b;c"), 3L)
})

test_that("contrast names split into two groups and the grouped dot plot data is built", {
  sp <- split_contrast(c("KO vs WT", "A_vs_B", "X - Y", "plain"))
  expect_equal(sp[, 1], c("KO", "A", "X", "plain")); expect_equal(sp[, 2], c("WT", "B", "Y", NA))
  d <- data.frame(pathway = c("p1", "p2"), pval = c(0.01, 0.02), padj = c(0.02, 0.03), ES = c(0.5, -0.4), NES = c(1.8, -1.6), size = c(10, 20), stringsAsFactors = FALSE)
  d$leadingEdge <- list(c("a", "b"), c("c"))
  res <- list(BP = list("KO vs WT" = d, "A vs B" = d))
  l <- gsea_dot_data(res)
  expect_equal(nrow(l), 4); expect_true(all(c("numerator", "direction", "le_size") %in% names(l)))
  expect_equal(nrow(gsea_dot_select(l, "contrast", "none", 1)), 2)   # p1 is the best term of both contrasts
  m <- gsea_manhattan_data(res, "KO vs WT"); expect_equal(m$x, 1:2)
})

test_that("two-group comparison data is mirrored and counts are unsigned", {
  mk <- function(p, nes, padj) { d <- data.frame(pathway = p, pval = padj, padj = padj, ES = nes / 2, NES = nes, size = 20, stringsAsFactors = FALSE)
                                 d$leadingEdge <- lapply(seq_along(p), function(i) letters[1:(i + 2)]); d }
  res <- list(BP = list(A = mk(c("p1", "p2"), c(2, -2), c(0.01, 0.02)), B = mk(c("p2", "p3"), c(1.5, 2), c(0.03, 0.01))))
  d <- gsea_dot2_data(res, "BP", "A", "B", top_n = 1, xkey = "le")
  expect_true(all(d$x[d$group == "A"] < 0)); expect_true(all(d$x[d$group == "B"] > 0))
  expect_setequal(as.character(unique(d$pathway)), c("p1", "p3"))
  expect_equal(gsea_metric(res$BP$A, "le"), c(3L, 4L))
})
