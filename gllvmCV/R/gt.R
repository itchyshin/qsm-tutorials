# Restrict replay to the tested item-intercept and item-slope model.
.gt_spec <- function(model, data = NULL, id = NULL) {
  if (!requireNamespace("gllvmTMB", quietly = TRUE))
    stop("Install gllvmTMB to refit this model.")
  link <- model$family_input$link
  ctl <- model$control
  if (!identical(model$family_input$family, "binomial") ||
      !link %in% c("logit", "probit") || !identical(ctl$integration, "laplace") ||
      isTRUE(ctl$aghq) || isTRUE(model$REML) || isTRUE(model$likelihood_weights$active) ||
      !is.null(ctl$start_from) || model$n_species != 1L)
    stop("Expected an unweighted binary logit or probit gllvmTMB Laplace model.")
  unit <- model$unit_col
  item <- model$trait_col
  if (!is.null(id) && !identical(id, unit))
    stop("id must name the fitted unit column.")
  vars <- all.vars(model$formula)
  if (length(vars) != 3L || vars[2] != item ||
      !identical(make.names(c(unit, vars), unique = TRUE), c(unit, vars)))
    stop("Expected simple response, trait, predictor and unit names.")
  fixed <- sprintf("%s ~ 0 + %s + %s:%s", vars[1], item, item, vars[3])
  recipe <- function(q) {
    if (!q) return(fixed)
    paste0(fixed, sprintf(" + latent(0 + %s | %s, d = %d, unique = FALSE)", item, unit, q))
  }
  compact <- function(x) gsub("[[:space:]]", "", x)
  rank <- if (identical(model$random, "z_B")) model$d_B else 0L
  if (!identical(compact(model$user_formula_text), compact(recipe(rank))))
    stop("Unsupported gllvmTMB formula. Expected trait intercepts and slopes with optional unit factors.")
  pri <- model[["prior_table"]]
  if (is.null(pri)) {
    if (isTRUE(model$penalised) || !is.null(ctl$loading_ridge) ||
        !is.null(ctl$fixed_effect_priors) || !is.null(ctl$kernel_psi_sd_prior))
      stop("Cannot replay penalties without the original prior table.")
    penalty <- "none"
  } else {
    if (!identical(pri, ctl$prior_table) ||
        !all((pri$class == "fixef" & startsWith(pri$prior, "normal(")) |
             (pri$class == "loading" & pri$coef == "all" & startsWith(pri$prior, "ridge("))))
      stop("Only normal fixed-effect and global loading ridge priors are supported.")
    penalty <- paste(pri$class, pri$coef, pri$prior, collapse = ", ")
  }

  original <- model$data_original
  if (is.null(data)) data <- original
  if (!is.data.frame(data) || !all(c(unit, vars) %in% names(data)))
    stop("Supply long data with the unit, response, trait and predictor columns.")
  if (!all(vapply(c(unit,vars), function(nm)
      identical(data[[nm]], original[[nm]]), logical(1))))
    stop("Use the original gllvmTMB data in fitted order, or omit data.")
  d <- data[c(unit, vars)]
  d[[unit]] <- as.character(d[[unit]])
  items <- levels(original[[item]])
  d[[item]] <- factor(d[[item]], levels = items)
  ids <- unique(d[[unit]])
  y <- d[[vars[1]]]
  x <- d[[vars[3]]]
  if (anyNA(d) || any(!nzchar(ids)) || !is.numeric(y) || !all(y %in% 0:1) ||
      !is.numeric(x) || !all(is.finite(x)) || anyDuplicated(d[c(unit, item)]) ||
      nrow(d) != length(ids) * length(items) ||
      any(x != x[match(d[[unit]], d[[unit]])]))
    stop("Expected one binary response per unit and trait and a numeric predictor constant within unit.")
  rows <- matrix(seq_len(nrow(d))[order(match(d[[unit]], ids), d[[item]])],
                 nrow = length(ids), byrow = TRUE, dimnames = list(ids, items))
  Y <- rows
  Y[] <- as.numeric(y[rows])

  fit <- function(train, test, q, seed, ic_n=NULL) {
    p <- pri
    if (!q && !is.null(p)) {
      p <- p[p$class != "loading", , drop = FALSE]
      if (!nrow(p)) p <- NULL
    }
    control <- gllvmTMB::gllvmTMBcontrol(aghq = FALSE, n_init = ctl$n_init,
                                         se = TRUE, priors = p)
    training <- d[as.vector(t(rows[train, , drop = FALSE])), , drop = FALSE]
    nd <- d[as.vector(t(rows[test, , drop = FALSE])), c(unit, item, vars[3]), drop = FALSE]
    f <- stats::as.formula(recipe(q))
    if (length(unique(training[[vars[3]]])) < 2L) stop("Constant training predictor.")
    for (retry in c(FALSE, TRUE)) {
      if (retry) control$optArgs <- list(control = list(rel.tol = 1e-13, iter.max = 3000, eval.max = 6000))
      set.seed(seed)
      m <- gllvmTMB::gllvmTMB(f, data = training, trait = item, unit = unit,
                              family = stats::binomial(link), control = control)
      if (!identical(m[["prior_table"]], p) ||
          !identical(m$control$fixed_effect_priors, ctl$fixed_effect_priors) ||
          !identical(m$control$loading_ridge, if (q) ctl$loading_ridge else NULL))
        stop("The refit changed the requested priors.")
      gradient <- gllvmTMB::gllvmTMB_diagnose(m, verbose = FALSE)$sanity$max_gradient
      objective <- m$objective_components$optimizer_reported
      if (isTRUE(m$opt$convergence == 0) && isTRUE(m$sd_report$pdHess) &&
          isTRUE(is.finite(gradient) & gradient <= 0.001) && isTRUE(is.finite(objective)))
          break
      reason <- paste("convergence", m$opt$convergence, "pdHess", m$sd_report$pdHess,
                      "max gradient", gradient, "objective", objective)
      if (retry) stop("gllvmTMB retry failed: ", reason)
      warning("Retrying with tighter nlminb tolerance: ", reason)
    }
    if (!is.null(ic_n)) return(.full_ic(m,objective,ic_n,retry))
    L <- if (q) gllvmTMB::extract_loadings(m) else matrix(0, length(items), 0, dimnames = list(items, NULL))
    pr <- stats::predict(m, nd, type = "link", re_form = ~0)
    if (!identical(rownames(L), items) || ncol(L) != q || any(!is.finite(L)) ||
        !identical(as.character(pr[[unit]]), nd[[unit]]) ||
        !identical(as.character(pr[[item]]), as.character(nd[[item]])) ||
        length(pr$est) != nrow(nd) || any(!is.finite(pr$est)))
      stop("Unexpected gllvmTMB loading or prediction order or nonfinite values.")
    eta <- matrix(pr$est, length(test), byrow = TRUE, dimnames = list(ids[test], items))
    list(eta = eta, L = L, objective = objective, gradient = gradient, retry = retry)
  }
  list(Y = Y, link = link, penalty = penalty, priors = pri, fit = fit)
}
