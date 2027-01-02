# New-record probabilities for independent binary outcomes conditional on
# standard normal factors. eta contains the fixed part only. Rows of L are
# item loadings including their scale. Never use the held-out responses here.

.normal_rule <- local({
  rules <- new.env(parent = emptyenv())
  function(n) {
    key <- as.character(n)
    if (!exists(key, rules, inherits = FALSE)) {
      # Golub-Welsch recurrence for the standard normal measure.
      J <- matrix(0, n, n)
      i <- seq_len(n - 1L)
      J[cbind(i, i + 1L)] <- sqrt(i)
      e <- eigen(J + t(J), symmetric = TRUE)
      rules[[key]] <- list(x = e$values, w = e$vectors[1L, ]^2)
    }
    rules[[key]]
  }
})

.patterns <- function(k) {
  bits <- as.matrix(expand.grid(rep(list(0:1), k)))
  rownames(bits) <- apply(bits, 1L, paste0, collapse = "")
  bits
}

# Sum products at shared nodes, in bounded chunks. The first item's bit
# changes fastest. Compute the survival probabilities directly in the tails.
.integrate_cells <- function(eta, L, inv, n) {
  rule <- .normal_rule(n)
  d <- ncol(L)
  size <- n^d
  ans <- numeric(2^length(eta))
  for (lo in seq.int(1, size, by = 8192L)) {
    idx <- (lo:min(size, lo + 8191L)) - 1
    weights <- rep(1, length(idx))
    z <- matrix(0, length(idx), d)
    for (j in seq_len(d)) {
      at <- idx %% n + 1L
      idx <- idx %/% n
      z[, j] <- rule$x[at]
      weights <- weights * rule$w[at]
    }
    lin <- z %*% t(L)
    state <- matrix(weights, ncol = 1L)
    for (j in seq_along(eta)) {
      h <- lin[, j] + eta[j]
      state <- cbind(state * inv(-h), state * inv(h))
    }
    ans <- ans + colSums(state)
  }
  ans
}

# For two probit responses the latent residuals add one to each variance.
# Sign changes give the four rectangles directly, avoiding tail subtraction.
.probit_pair <- function(a, L, tol) {
  V <- diag(2L) + tcrossprod(L)
  b <- a / sqrt(diag(V))
  R <- stats::cov2cor(V)
  if (!all(is.finite(V)) || !is.finite(R[1,2]) || abs(R[1,2]) >= 1)
    stop("Cannot resolve the latent correlation for this pair.")
  apply(2 * .patterns(2L) - 1, 1L, function(signs) {
    prob <- mvtnorm::pmvnorm(upper=unname(signs*b), corr=R*tcrossprod(signs),
                             algorithm=mvtnorm::TVPACK(abseps=tol))
    if (!identical(attr(prob,"msg"),"Normal Completion"))
      stop("Bivariate normal calculation failed.")
    as.numeric(prob)
  })
}

.one_set <- function(eta, L, link, tol) {
  k <- ncol(eta)
  inv <- if (link == "probit") stats::pnorm else stats::plogis
  # Orthogonal projection preserves the Gaussian distribution of the
  # selected linear predictors, even if the fitted rank exceeds set size.
  if (ncol(L) > k) {
    s <- svd(L, nv = 0)
    L <- sweep(s$u, 2L, s$d, "*")
  }
  L <- L[, colSums(abs(L)) > 0, drop = FALSE]
  values <- unique(eta)
  keys <- function(m) do.call(paste, c(lapply(seq_len(k), function(i)
    sprintf("%.17g", m[, i] + 0)), sep = "|"))
  map <- match(keys(eta), keys(values))
  out <- matrix(0, nrow(values), 2^k)
  refinements <- numeric(nrow(values))
  nodes <- integer(nrow(values))
  for (i in seq_len(nrow(values))) {
    a <- values[i, ]
    if (k == 1L && link == "probit") {
      out[i, ] <- inv(c(-a, a) / sqrt(1 + sum(L^2)))
    } else if (!ncol(L)) {
      out[i, ] <- .integrate_cells(a, L, inv, 1L)
    } else {
      prev <- NULL
      stable <- FALSE
      for (n in c(7L, 11L, 17L, 25L, 35L, 51L, 75L, 105L, 151L, 211L, 301L)) {
        if (n^ncol(L) > 1600000) break
        val <- .integrate_cells(a, L, inv, n)
        if (!is.null(prev)) {
          err <- max(abs(val - prev))
          if (err <= tol) {
            stable <- TRUE
            break
          }
        }
        prev <- val
      }
      if (!stable && k == 2L && link == "probit") {
        out[i, ] <- .probit_pair(a, L, tol)
        next
      }
      if (!stable) stop("Quadrature did not stabilise for ",
        paste(colnames(eta), collapse = ", "), " at record ", match(i, map),
        ". No score returned.")
      out[i, ] <- val
      refinements[i] <- err
      nodes[i] <- n
    }
  }
  if (any(!is.finite(out)) || any(out < 0) || max(abs(rowSums(out)-1)) > 1e-10)
    stop("Invalid joint probability table.")
  out <- out[map, , drop = FALSE]
  dimnames(out) <- list(rownames(eta), rownames(.patterns(k)))
  attr(out, "max_change") <- max(refinements)
  attr(out, "nodes_per_axis") <- max(nodes)
  out
}

.joint_probs <- function(eta, L, link, sets, tol = 1e-10) {
  if (!is.matrix(eta) || !is.numeric(eta) || !nrow(eta) || !ncol(eta) ||
      any(!is.finite(eta)) || is.null(colnames(eta)) || anyNA(colnames(eta)) ||
      any(!nzchar(colnames(eta))) || anyDuplicated(colnames(eta)))
    stop("Supply finite fixed predictors with unique item names.")
  if (!is.matrix(L) || !is.numeric(L) || any(!is.finite(L)) ||
      !identical(rownames(L), colnames(eta)))
    stop("Loading rows must match the predictor columns in order.")
  if (!is.character(link) || length(link) != 1L || !link %in% c("logit", "probit"))
    stop("Use logit or probit.")
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0 || tol > .001)
    stop("Supply a positive tolerance no larger than 0.001.")
  if (!is.list(sets) || !length(sets)) stop("Specify one or more item sets.")
  ids <- vapply(sets, function(s) {
    if (!is.character(s) || !length(s) || length(s) > 4L || anyDuplicated(s) ||
        !all(s %in% colnames(eta))) stop("Each set needs one to four distinct known items.")
    paste(sort(match(s, colnames(eta))), collapse = ",")
  }, character(1))
  if (anyDuplicated(ids)) stop("Repeated item set.")
  ans <- lapply(sets, function(s)
    .one_set(eta[, s, drop = FALSE], L[s, , drop = FALSE], link, tol))
  attr(ans, "sets") <- sets
  ans
}
