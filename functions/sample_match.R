# ==========================================================
# Automatic matching of expression column names to the sample names of the sample sheet.
# Generic rules, strongest first, per candidate column of the sheet:
#   1 identical   2 identical ignoring case / punctuation   3 the sheet name is one whole token of the column name
#   (tokens = pieces between _ - . space)   4 the column name starts with the sheet name   5 the sheet name occurs inside it (>= 3 characters)
# Within a rule the longest sheet name wins; a tie between different names, or two columns claiming the same sample, leaves the column unmatched.
# The sheet column that matches most expression columns is used (the preferred one is kept when it matches at least 90 % as many as the best).
# ==========================================================
.norm_id <- function(x) tolower(gsub("[^A-Za-z0-9]", "", as.character(x)))

match_one_column <- function(cols, ids) {
  ids <- as.character(ids); ok <- !is.na(ids) & nzchar(ids); ids <- ids[ok]
  n <- length(cols); res <- rep(NA_character_, n); rank <- rep(NA_integer_, n)
  nc <- .norm_id(cols); ni <- .norm_id(ids)
  for (i in seq_len(n)) {
    tok <- .norm_id(strsplit(as.character(cols[i]), "[^A-Za-z0-9]+")[[1]]); tok <- tok[nzchar(tok)]
    cand <- list(which(ids == cols[i]), which(ni == nc[i]), which(ni %in% tok),
                 which(startsWith(nc[i], ni) & nchar(ni) >= 2), which(nchar(ni) >= 3 & vapply(ni, function(p) grepl(p, nc[i], fixed = TRUE), logical(1))))
    for (r in seq_along(cand)) {
      h <- cand[[r]]; if (!length(h)) next
      L <- nchar(ni[h]); h <- h[L == max(L)]
      if (length(unique(ids[h])) == 1) { res[i] <- ids[h[1]]; rank[i] <- r }
      break                                   # an ambiguous hit at this level is not rescued by a weaker rule
    }
  }
  dup <- res[!is.na(res)][duplicated(res[!is.na(res)])]
  if (length(dup)) {                          # two columns claim one sample: the stronger rule wins, a tie leaves both unmatched
    for (d in unique(dup)) {
      w <- which(res == d); best <- w[rank[w] == min(rank[w])]
      drop <- if (length(best) == 1) setdiff(w, best) else w
      res[drop] <- NA_character_; rank[drop] <- NA_integer_
    }
  }
  setNames(res, cols)
}

# meta: data frame (the sample sheet); prefer: name of the column the user selected as sample column
match_sample_names <- function(cols, meta, prefer = NULL) {
  cols <- as.character(cols)
  cand <- names(meta)[vapply(meta, function(v) (is.character(v) || is.factor(v)) && sum(!is.na(v)) > 0 &&
                               length(unique(v[!is.na(v)])) >= 0.8 * sum(!is.na(v)), logical(1))]
  if (!length(cand)) return(list(map = setNames(rep(NA_character_, length(cols)), cols), by = NA_character_, n = 0L))
  maps <- lapply(setNames(cand, cand), function(cn) match_one_column(cols, meta[[cn]]))
  score <- vapply(maps, function(m) sum(!is.na(m)), numeric(1))
  by <- if (!is.null(prefer) && prefer %in% cand && score[[prefer]] >= 0.9 * max(score)) prefer else names(score)[which.max(score)]
  list(map = maps[[by]], by = by, n = as.integer(score[[by]]))
}
