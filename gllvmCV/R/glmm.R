.glmm_spec <- function(model, data=NULL, id=NULL, qsm_starts=FALSE) {
  if (!requireNamespace("glmmTMB", quietly=TRUE)) stop("Install glmmTMB.")
  info <- model$modelInfo
  fam <- stats::family(model)
  f <- stats::formula(model)
  fr <- model$frame
  if (fam$family!="binomial" || !fam$link %in% c("probit","logit") ||
      isTRUE(info$REML) || length(info$map) || length(info$contrasts) ||
      any(c("weights","offset") %in% names(model$call)) ||
      !identical(info$allForm$ziformula[[2]],0) || !is.symbol(f[[2]]))
    stop("Use an unweighted binary logit or probit model without zero inflation or parameter constraints.")
  if (!is.null(data)) {
    if (!is.data.frame(data) || !all(names(fr) %in% names(data)) ||
        !all(vapply(names(fr), function(n) identical(data[[n]],fr[[n]]),logical(1))))
      stop("Supply the original long data in model-frame order or omit data.")
  }
  group <- info$grpVar
  if (length(group)!=1L || (!is.null(id) && !identical(id,group)))
    stop("Start from a model with one rr term grouped by record ID. Include rank zero in ranks.")
  rhs <- f[[3]]
  rr <- rhs[[3]]
  if (!is.call(rr) || !identical(rr[[1]],as.name("rr")) ||
      length(rr)!=3L || !identical(rr[[2]][[1]],as.name("|")))
    stop("Put one rr(0 + item | id, d = ...) term last.")
  item <- all.vars(rr[[2]][[2]])
  if (length(item)!=1L || !is.factor(fr[[item]]) ||
      !identical(rr[[2]][[2]],call("+",0,as.name(item))) ||
      !identical(rr[[2]][[3]],as.name(group)) || !identical(rhs[[1]],as.name("+")))
    stop("Use a factor item with rr(0 + item | id, d = ...).")
  fixed <- rhs[[2]]
  base <- call("+",0,as.name(item))
  vars <- setdiff(all.vars(fixed),item)
  if (!(identical(fixed,base) || (length(vars)==1L &&
      identical(fixed,call("+",base,call(":",as.name(item),as.name(vars)))) &&
      is.numeric(fr[[vars]]) && all(is.finite(fr[[vars]])))))
    stop("Use 0 + item with an optional item:numeric_predictor.")
  ids <- unique(as.character(fr[[group]]))
  items <- levels(fr[[item]])
  pos <- match(as.character(fr[[group]]),ids) + (as.integer(fr[[item]])-1L)*length(ids)
  if (anyNA(pos) || anyDuplicated(pos) || length(pos)!=length(items)*length(ids))
    stop("Require exactly one row per study and item.")
  fr <- fr[order(pos),,drop=FALSE]
  if (length(vars) && any(fr[[vars]] != rep(fr[[vars]][seq_along(ids)],length(items))))
    stop("Use a predictor constant within each record.")
  Y <- matrix(fr[[as.character(f[[2]])]],length(ids),dimnames=list(ids,items))
  pp <- info$priors
  if (length(pp)) {
    pp <- as.data.frame(pp)
    if (!all(pp$class %in% c("fixef","ranef")) ||
        !all(grepl("^normal[(]",pp$prior)) ||
        any(pp$class=="ranef" & pp$coef!=group))
      stop("Only named normal fixed-effect and rr loading penalties are supported.")
  } else pp <- NULL
  refit <- function(train,test,q,seed,ic_n=NULL) {
    ff <- f
    if (q==0L) ff[[3]] <- fixed else ff[[3]][[3]][[3]] <- as.integer(q)
    pr <- pp
    if (!q && !is.null(pr)) pr <- pr[pr$class!="ranef",,drop=FALSE]
    if (!NROW(pr)) pr <- NULL
    tr <- droplevels(fr[fr[[group]] %in% ids[train],,drop=FALSE])
    nd <- fr[fr[[group]] %in% ids[test],,drop=FALSE]
    nd[[as.character(f[[2]])]] <- NULL
    if (length(vars) && length(unique(tr[[vars]])) < 2L) stop("Constant training predictor.")
    multi <- qsm_starts && is.null(ic_n)
    if (multi) {
      res <- .qsm_fit(ff,tr,fam,pr,Y[train,,drop=FALSE],q,length(vars))
      z <- res$model
      g <- res$gradient
      retry <- res$starts > 6L
    } else {
      for (retry in c(FALSE,TRUE)) {
        if (retry) warning("Retrying with BFGS after failed checks. Gradient ", g,
                           " pdHess ",z$sdr$pdHess," convergence ",z$fit$convergence,
                           " ",paste(warnings, collapse=" "))
        ctl <- if (retry) glmmTMB::glmmTMBControl(optimizer=stats::optim,
          optArgs=list(method="BFGS"),optCtrl=list(maxit=4000,reltol=1e-13)) else
          glmmTMB::glmmTMBControl(optCtrl=list(iter.max=3000,eval.max=6000,rel.tol=1e-11))
        warnings <- character()
        z <- withCallingHandlers(glmmTMB::glmmTMB(ff,data=tr,family=fam,priors=pr,control=ctl),
          warning=function(w) {
            warnings <<- c(warnings,conditionMessage(w))
            invokeRestart("muffleWarning")
          })
        g <- max(abs(z$obj$gr(z$fit$par)))
        if (isTRUE(z$sdr$pdHess) && z$fit$convergence==0 && is.finite(g) &&
            g<=.001 && !length(warnings)) break
        if (retry) stop("Failed convergence, curvature or gradient check. ",paste(warnings,collapse=" "))
      }
    }
    if (NROW(pr) && !identical(as.data.frame(z$modelInfo$priors),pr))
      stop("Penalty table changed during refit.")
    if (!is.null(ic_n)) return(.full_ic(z,z$fit$objective,ic_n,retry))
    eta <- matrix(stats::predict(z,newdata=nd,type="link",re.form=NA,
      allow.new.levels=TRUE),length(test),dimnames=list(ids[test],items))
    L <- matrix(0,length(items),q,dimnames=list(items,NULL))
    if (q) {
      L[] <- z$obj$env$report(z$obj$env$last.par.best)$fact_load[[1]][,seq_len(q),drop=FALSE]
      V <- as.matrix(glmmTMB::VarCorr(z)$cond[[group]])
      if (max(abs(tcrossprod(L)-V))>1e-6) stop("Loading covariance mismatch.")
    }
    list(eta=eta,L=L,objective=z$fit$objective,gradient=g,retry=retry,
         starts=if (multi) res$starts else 1L+retry,
         selected=if (multi) res$selected else 1L+retry)
  }
  list(Y=Y,link=fam$link,penalty=if(is.null(pp)) "none" else paste(unique(pp$prior),collapse=", "),
       priors=pp,fit=refit)
}

# Match worked-examples/models.R. Only training responses enter the starts.
.qsm_fit <- function(ff,tr,fam,pr,Y,q,nx) {
  p <- ncol(Y)
  one <- function(s,bfgs) {
    i <- if (bfgs) s-18L else s
    set.seed(12345 + 100*q + i)
    start <- list(beta=c(fam$linkfun(colMeans(Y)),rep(0,p*nx)))
    if (q) start$theta <- stats::rnorm(p*q-q*(q-1)/2,sd=.35)
    if (s>1) start$beta <- start$beta+stats::rnorm(length(start$beta),sd=.15)
    ctl <- if (bfgs) glmmTMB::glmmTMBControl(optimizer=stats::optim,
      optArgs=list(method="BFGS"),optCtrl=list(maxit=3000,reltol=1e-12)) else
      glmmTMB::glmmTMBControl(optCtrl=list(iter.max=3000,eval.max=6000,rel.tol=1e-11))
    z <- glmmTMB::glmmTMB(ff,data=tr,family=fam,priors=pr,control=ctl,start=start)
    g <- max(abs(z$obj$gr(z$fit$par)))
    if (!isTRUE(z$sdr$pdHess) || z$fit$convergence!=0 || !is.finite(g) ||
        g>.001 || !all(is.finite(c(z$fit$par,z$fit$objective))))
      stop("Invalid fit or gradient")
    list(model=z,gradient=g,selected=s)
  }
  best <- NULL
  errors <- character()
  for (s in 1:24) {
    candidate <- tryCatch(one(s,s>18),warning=identity,error=identity)
    if (inherits(candidate,"condition")) {
      errors <- c(errors,conditionMessage(candidate))
    } else if (is.null(best) || candidate$model$fit$objective < best$model$fit$objective)
      best <- candidate
    if (s %in% c(6,18,24) && !is.null(best)) {
      best$starts <- s
      return(best)
    }
    if (s==6L) warning("Retrying with additional starts.")
  }
  stop("All 24 starts failed. ",paste(unique(errors),collapse=" | "))
}
