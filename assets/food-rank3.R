# Use the sensitivity analysis with 12 starts per model. Run serially.
food_rank3 <- function(food, year = TRUE, route = "fresh",
                       directory = "../analysis/food-rank3") {
  stopifnot(route %in% c("saved","fresh"), is.logical(year), length(year)==1)
  y <- food$Y
  a <- data.frame(x=unname(food$x))
  stopifnot(all(dim(y)==c(227,11)), all(y %in% 0:1), all(is.finite(a$x)))
  if (route=="saved") {
    ref <- read.csv(file.path(directory,"food.csv"))
    stopifnot(all(as.matrix(ref[-1])==y), max(abs(ref$x-a$x))<1e-10)
    runs <- readRDS(file.path(directory,"pts.rds"))[if(year) 13:24 else 73:84]
  } else {
    if(!requireNamespace("glmmTMB",quietly=TRUE)) stop("Install glmmTMB")
    library(glmmTMB)
    # Three rotated dimensions require 11 + 10 + 9 free loading parameters.
    d <- data.frame(value=c(y), x=rep(a$x,11), unit=factor(rep(1:227,11)),
                    trait=factor(rep(1:11, each=227)))
    f <- if (year) value ~ 0 + trait + trait:x + rr(0 + trait | unit, d=3) else
      value ~ 0 + trait + rr(0 + trait | unit, d=3)
    pr <- data.frame(prior="normal(0,0.75)", class="ranef", coef="unit")
    ctrl <- glmmTMBControl(optCtrl=list(iter.max=3000, eval.max=6000, rel.tol=1e-11))
    one <- function(s) {
      set.seed(12645+s)
      b <- c(qnorm(pmin(.999, pmax(.001, colMeans(y)))), rep(0, 11*year))
      th <- rnorm(30, sd=.35)
      if (s>1) b <- b + rnorm(length(b), sd=.15)
      w <- character()
      m <- withCallingHandlers(
        glmmTMB(f, data=d, family=binomial("probit"), start=list(beta=b,theta=th),
                priors=pr, control=ctrl),
        warning=function(e) {
          w <<- c(w,conditionMessage(e))
          invokeRestart("muffleWarning")
        })
      o <- m$fit
      g <- max(abs(m$obj$gr(o$par)))
      S <- as.matrix(VarCorr(m)$cond$unit)
      ok <- !length(w) && isTRUE(m$sdr$pdHess) && o$convergence==0 &&
        g<=.001 && all(is.finite(c(o$par,o$objective,S)))
      list(b=unname(fixef(m)$cond), S=S, g=g, nll=o$objective, ok=ok,
           w=w, pd=m$sdr$pdHess, code=o$convergence)
    }
    runs <- lapply(seq_len(12), function(s)
      tryCatch(one(s), error=function(e) list(ok=FALSE,w=conditionMessage(e))))
  }
  good <- which(vapply(runs,function(z) isTRUE(z$ok),logical(1)))
  if(!length(good)) stop("None of the 12 starts passed. Inspect the warnings and inputs.")
  selected <- good[which.min(vapply(runs[good],function(z) z$nll,numeric(1)))]
  fit <- runs[[selected]]
  V <- fit$S + diag(11)
  dimnames(V) <- list(food$name,food$name)
  list(passed=length(good),selected=selected, gradient=fit$g,
       correlation=cov2cor(V), communality=1-1/diag(V), beta=fit$b,
       scale=sqrt(diag(V)), attempts=runs)
}

food_pair <- function(fit, s, t, year=2018) {
  stopifnot(s!=t, length(year)==1, length(fit$beta)%in%c(11,22))
  eta <- fit$beta[1:11]
  if(length(fit$beta)==22) eta <- eta + fit$beta[12:22]*(year-2018)/10
  z <- unname(eta/fit$scale)
  rho <- fit$correlation[s,t]
  both <- integrate(function(v) dnorm(v)*pnorm((z[t]+rho*v)/sqrt(1-rho^2)),
                    lower=-z[s],upper=Inf,rel.tol=1e-10)$value
  ps <- pnorm(z[s]); pt <- pnorm(z[t])
  stopifnot(ps>0,ps<1)
  100*c(food=ps, emissions=pt, both=both, with=both/ps, without=(pt-both)/(1-ps))
}
