# Refit from the stored response and raw numeric predictors. Never evaluate
# model$call, which can refer to a different data set in the caller's session.
.gg_spec <- function(model, data = NULL, id = NULL) {
    if (!requireNamespace("gllvm", quietly = TRUE) || !inherits(model, "gllvm"))
        stop("A fitted gllvm model and the gllvm package are required.")
    if (!is.null(data)) stop("gllvm uses the data stored in the model. Omit data.")
    Y <- model$y
    link <- unique(model$link)
    if (!is.matrix(Y) || !is.numeric(Y) || !all(Y %in% 0:1) ||
        !identical(unique(model$family), "binomial") ||
        !isTRUE(all(model$Ntrials == 1)) || !length(model$Ntrials) ||
        length(link) != 1L || !link %in% c("probit", "logit") ||
        !identical(model$method, "LA"))
        stop("gllvm requires complete binary outcomes and LA with probit or logit link.")
    allowed <- c("y", "X", "formula", "family", "link", "method", "num.lv",
                 "Ntrials", "scale.X", "seed", "sd.errors", "num.lv.c", "num.RR",
                 "quadratic", "row.eff", "randomB", "beta0com")
    extra <- setdiff(names(as.list(model$call)[-1L]), allowed)
    if (length(extra)) stop("Unsupported gllvm arguments: ", paste(extra, collapse = ", "))
    if (!isTRUE(all(c(model$num.lv.c, model$num.RR, model$num.lvcor) == 0)) ||
        !identical(model$row.eff, FALSE) || !identical(model$quadratic, FALSE) ||
        !identical(model$randomB, FALSE) || !identical(model$beta0com, FALSE) ||
        !is.null(model$TR) || !is.null(model$randomX) || !is.null(model$lv.X))
        stop("Only unconstrained gllvm factors with outcome-specific fixed effects are supported.")
    X <- model[["X"]]
    if (!is.null(X)) {
        X <- as.data.frame(X)
        if (!ncol(X) || nrow(X) != nrow(Y) ||
            !all(vapply(X, is.numeric, logical(1))) || any(!is.finite(as.matrix(X))) ||
            !identical(attr(model$terms, "intercept"), 1L) ||
            !identical(attr(model$terms, "term.labels"), names(X)) ||
            !identical(colnames(model$X.design), names(X)) ||
            !isTRUE(all.equal(as.matrix(X), model$X.design, check.attributes = FALSE)))
            stop("Use simple additive numeric predictors with an intercept and scale.X = FALSE.")
        form <- stats::reformulate(names(X))
    } else if (!is.null(model$params$Xcoef)) {
        stop("Missing raw predictors in gllvm model.")
    }
    if (!is.null(id)) {
        if (length(id) != nrow(Y)) stop("Supply one record ID per gllvm row.")
        rownames(Y) <- as.character(id)
    }
    if (is.null(rownames(Y))) rownames(Y) <- as.character(seq_len(nrow(Y)))
    if (is.null(colnames(Y)) || anyNA(rownames(Y)) || anyNA(colnames(Y)) ||
        anyDuplicated(rownames(Y)) || anyDuplicated(colnames(Y)) ||
        any(!nzchar(c(rownames(Y), colnames(Y)))))
        stop("Record IDs and outcome names must be unique and nonempty.")

    fit <- function(train, test, q, seed, ic_n=NULL) {
        if (length(q) != 1L || !is.finite(q) || q < 0 || q != floor(q) || q >= ncol(Y))
            stop("Invalid gllvm factor rank.")
        yt <- Y[train, , drop = FALSE]
        if (is.null(X)) {
            g <- gllvm::gllvm(y = yt, family = "binomial", method = "LA",
                              link = link, num.lv = q, seed = seed)
        } else {
            xt <- X[train, , drop = FALSE]
            if (qr(cbind(1, as.matrix(xt)))$rank != ncol(X) + 1L)
                stop("Rank-deficient gllvm training design.")
            g <- gllvm::gllvm(y = yt, X = xt, formula = form, family = "binomial",
                              method = "LA", link = link, num.lv = q, seed = seed,
                              scale.X = FALSE)
        }
        if (!isTRUE(g$convergence) || !is.finite(g$logL))
            stop("gllvm failed to converge.")
        H <- g$Hess$Hess.full
        if (!is.matrix(H) || !all(is.finite(H)) ||
            min(eigen(H, symmetric = TRUE, only.values = TRUE)$values) <= 0)
            stop("gllvm Hessian is missing or not positive definite.")
        obj <- g$TMBfn
        par <- obj$env$last.par.best
        if (length(obj$env$random)) par <- par[-obj$env$random]
        gradient <- max(abs(obj$gr(par)))
        # Apply the gllvm gradient.check warning threshold as a fold failure.
        if (!is.finite(gradient) || gradient > 0.05)
            stop(sprintf("Invalid gllvm maximum absolute gradient %g (limit 0.05).", gradient))
    if (!is.null(ic_n)) return(.full_ic(g,-as.numeric(g$logL),ic_n))
        p <- g$params
        eta <- matrix(p$beta0, nrow = length(test), ncol = ncol(Y), byrow = TRUE,
                      dimnames = list(rownames(Y)[test], colnames(Y)))
        if (!is.null(X))
            eta[] <- eta + as.matrix(X[test, , drop = FALSE]) %*% t(p$Xcoef)
        # theta has a unit diagonal. The latent SDs supply the column scales.
        L <- if (q) sweep(p$theta, 2L, p$sigma.lv, "*") else
            matrix(numeric(), ncol(Y), 0L, dimnames = list(colnames(Y), NULL))
        if (!identical(rownames(L), colnames(Y)) || ncol(L) != q ||
            !all(is.finite(c(eta, L)))) stop("Invalid gllvm predictions or loadings.")
        list(eta = eta, L = L, objective = -as.numeric(g$logL), gradient = gradient)
    }
    list(Y = Y, link = link, penalty = "none", fit = fit)
}
