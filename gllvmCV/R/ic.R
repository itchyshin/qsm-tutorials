# Called only after the engine's convergence, gradient and curvature checks.
.full_ic <- function(fit, objective, n, retry=FALSE) {
  ll <- stats::logLik(fit)
  k <- attr(ll,"df")
  l <- as.numeric(ll)
  if (length(l)!=1L || !is.finite(l) || length(k)!=1L || !is.finite(k) ||
      k<=0 || abs(l+objective)>1e-6)
    stop("Invalid likelihood, parameter count or objective mismatch.")
  data.frame(logLik=l,df=k,AIC=-2*l+2*k,BIC=-2*l+log(n)*k,retry=retry)
}

.information <- function(a,ranks,seed,unit) {
  n <- if (unit=="records") nrow(a$Y) else length(a$Y)
  do.call(rbind,lapply(ranks,function(q) {
    blank <- data.frame(logLik=NA_real_,df=NA_real_,AIC=NA_real_,
                        BIC=NA_real_,retry=FALSE)
    notes <- character()
    z <- if (!identical(a$penalty,"none")) {
      notes <- "Penalised comparison. Ordinary AIC and BIC withheld for all ranks."
      blank
    } else tryCatch(withCallingHandlers({
      set.seed(seed)
      if (any(apply(a$Y,2,function(x) length(unique(x))<2L)))
        stop("Constant response item.")
      a$fit(seq_len(nrow(a$Y)),NULL,q,seed,ic_n=n)
    },warning=function(w) {
      notes <<- c(notes,conditionMessage(w))
      invokeRestart("muffleWarning")
    }),error=function(e) {
      notes <<- c(notes,conditionMessage(e))
      blank
    })
    z$retry <- isTRUE(z$retry) || any(startsWith(notes, "Retrying with "))
    data.frame(rank=q,n=n,unit=unit,z,eligible=is.finite(z$AIC),
               message=paste(notes,collapse=" | "))
  }))
}
