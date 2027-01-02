# One fold. MAE compares a percentage for the fold. Brier sums over all
# patterns, even for a single item (twice the conventional binary MSE).
.score_fold <- function(prob, Y) {
  sets <- attr(prob, "sets")
  if (!length(sets) || length(prob) != length(sets) || !is.matrix(Y) ||
      !is.numeric(Y) || any(!Y %in% 0:1) || !nrow(Y) ||
      is.null(rownames(Y)) || anyDuplicated(rownames(Y)) ||
      anyNA(rownames(Y)) || any(!nzchar(rownames(Y))) || anyDuplicated(colnames(Y)))
    stop("Supply complete binary responses with unique record IDs and item names.")
  result <- do.call(rbind, lapply(seq_along(sets), function(i) {
    s <- sets[[i]]
    p <- prob[[i]]
    if (!identical(rownames(p), rownames(Y)) ||
        !identical(colnames(p), rownames(.patterns(length(s)))) ||
        !all(s %in% colnames(Y)) || any(!is.finite(p)) || any(p < 0) ||
        max(abs(rowSums(p) - 1)) > 1e-10)
      stop("Check record order, items and probability patterns.")
    code <- 1 + drop(Y[, s, drop = FALSE] %*% 2^(seq_along(s) - 1))
    pred <- mean(p[, ncol(p)])
    hits <- sum(code == ncol(p))
    p[cbind(seq_len(nrow(p)), code)] <- p[cbind(seq_len(nrow(p)), code)] - 1
    data.frame(set = i, order = length(s), n = nrow(Y), hits = hits,
               predicted_pct = 100 * pred, observed_pct = 100 * hits/nrow(Y),
               mae_pp = 100 * abs(pred - hits/nrow(Y)), brier = mean(rowSums(p^2)))
  }))
  attr(result, "sets") <- sets
  attr(result, "ids") <- rownames(Y)
  result
}

# One division, with one score table per fold in the same set order.
.score_division <- function(folds) {
  if (length(folds) < 2L) stop("Need at least two folds.")
  if (anyDuplicated(unlist(lapply(folds, attr, "ids"), use.names = FALSE)))
    stop("A record occurs in multiple test folds.")
  ref <- folds[[1L]]
  if (!all(vapply(folds, function(z) is.data.frame(z) && nrow(z) > 0 &&
      length(attr(z, "ids")) == z$n[1L] &&
      length(attr(z, "sets")) == nrow(z) &&
      identical(attr(z, "sets"), attr(ref, "sets")) &&
      identical(z$set, ref$set) && identical(z$order, ref$order) &&
      all(is.finite(z$mae_pp)) && all(is.finite(z$brier)) &&
      length(unique(z$n)) == 1L && all(z$n > 0), logical(1))))
    stop("Incomplete or inconsistent fold scores.")
  z <- do.call(rbind, folds)
  do.call(rbind, lapply(sort(unique(z$order)), function(k) {
    a <- z[z$order == k, ]
    data.frame(order = k, sets = sum(ref$order == k), folds = length(folds),
      mae_pp = mean(a$mae_pp), brier = stats::weighted.mean(a$brier, a$n))
  }))
}
