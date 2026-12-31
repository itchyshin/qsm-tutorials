# Shared functions for the two maps. Run the preparation scripts first.
library(glmmTMB)
library(mvtnorm)

read_map <- function(map) {
  stopifnot(map %in% c("wash", "food"))
  if (map == "wash") {
    a <- read.csv("prepared/wash-outcomes.csv", check.names = FALSE)
    b <- read.csv("prepared/wash-inclusion.csv")
    stopifnot(!anyDuplicated(a$record_id), !anyDuplicated(b$record_id),
              setequal(a$record_id, b$record_id))
    x <- b$gesi[match(a$record_id, b$record_id)]
    Y <- as.matrix(a[-1])
    Y <- Y[,colSums(Y) >= 10]
    stopifnot(all(dim(Y) == c(463,21)), sum(x) == 105)
    pair <- match(c("Knowledge of WASH", "Service quality"), colnames(Y))
  } else {
    a <- readRDS("prepared/food-input.rds")
    Y <- a$Y
    x <- a$X$year_dec
    stopifnot(all(dim(Y) == c(227,11)), all(x == (a$year - 2018)/10))
    pair <- c(1,3)
  }
  stopifnot(all(Y %in% 0:1), all(is.finite(x)), !anyNA(pair))
  list(map=map, Y=Y, x=x, pair=pair, rank=if (map=="wash") 2L else 3L)
}

# One optimisation. At rank zero the items are independent given x.
fit_once <- function(a, q, s, adjusted, loading_sd, fixed_sd, bfgs,
                     initial, cv, bootstrap_seed) {
  Y <- a$Y
  n <- nrow(Y)
  p <- ncol(Y)
  d <- data.frame(value=c(Y), x=rep(a$x,p), unit=factor(rep(seq_len(n),p)),
                  trait=factor(rep(seq_len(p),each=n)))
  fixed <- if (adjusted) ~0+trait+trait:x else ~0+trait
  model <- if (adjusted) value~0+trait+trait:x else value~0+trait
  if (q > 0) model <- update(model, . ~ . + rr(0+trait|unit,d=q))
  priors <- NULL
  if (is.finite(fixed_sd)) {
    priors <- data.frame(prior=sprintf("normal(0,%s)",fixed_sd), class="fixef",
                         coef=colnames(model.matrix(fixed,d)))
  }
  if (q && is.finite(loading_sd)) {
    priors <- rbind(priors, data.frame(prior=sprintf("normal(0,%s)",loading_sd),
                                      class="ranef",coef="unit"))
  }
  if (a$map=="wash" && adjusted && !cv && is.null(bootstrap_seed)) {
    # First use the package default. Perturb the first finite solution for
    # subsequent starts, using the seeds 101, 202, ..., 606.
    set.seed(101L*s)
    start <- NULL
    if (s>1) {
      if (is.null(initial)) {
        template <- glmmTMB(model,data=d,family=binomial("probit"),
                            priors=priors,doFit=FALSE)$parameters
        initial <- list(b=template$beta,theta=template$theta)
      }
      start <- list(beta=unname(initial$b+rnorm(length(initial$b),sd=.15)),
                    theta=unname(initial$theta+rnorm(length(initial$theta),sd=.15)))
    }
  } else if (is.null(initial)) {
    offset <- if (bfgs && cv) 18 else if (bfgs && adjusted && !is.null(bootstrap_seed)) 12 else 0
    set.seed(12345 + 100*q + s - offset)
    means <- colMeans(Y)
    if (!cv) means <- pmin(.999,pmax(.001,means))
    start <- list(beta=c(qnorm(means),rep(0,p*adjusted)))
    if (q) start$theta <- rnorm(p*q-q*(q-1)/2,sd=.35)
    if (s>1) start$beta <- start$beta+rnorm(length(start$beta),sd=.15)
  } else if (!adjusted && is.null(bootstrap_seed) && a$map=="wash") {
    # For the three starts without the inclusion indicator we used the
    # adjusted intercepts and loadings, with two small perturbations.
    shift <- c(0,.08,-.08)[s]
    start <- list(beta=initial$b[1:21]+shift*sin(seq_len(21)),
                  theta=initial$theta+shift*sin(seq_along(initial$theta)+21))
  } else {
    # WASH bootstrap starts are centred on the original estimates.
    set.seed(bootstrap_seed + 10000*s)
    start <- list(beta=initial$b,theta=initial$theta)
    if (s>1) {
      start$beta <- start$beta+rnorm(length(start$beta),sd=.15)
      start$theta <- start$theta+rnorm(length(start$theta),sd=.15)
    }
  }
  control <- glmmTMBControl(optCtrl=list(iter.max=3000,eval.max=6000,rel.tol=1e-11))
  if (bfgs) {
    limits <- if (cv || (adjusted && !is.null(bootstrap_seed))) {
      list(maxit=3000,reltol=1e-12)
    } else list(maxit=4000,reltol=1e-13)
    control <- glmmTMBControl(optimizer=optim,optArgs=list(method="BFGS"),optCtrl=limits)
  }
  warnings <- character()
  fit <- withCallingHandlers(
    glmmTMB(model,data=d,family=binomial("probit"),start=start,priors=priors,control=control),
    warning=function(w) {
      warnings <<- c(warnings,conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  o <- fit$fit
  g <- max(abs(fit$obj$gr(o$par)))
  S <- if(q) as.matrix(VarCorr(fit)$cond$unit) else matrix(0,p,p)
  ok <- !length(warnings) && isTRUE(fit$sdr$pdHess) && o$convergence==0 &&
    is.finite(g) && g<=.001 && all(is.finite(c(o$par,o$objective,S)))
  B <- NULL
  if (ok && a$map=="wash" && adjusted && !cv && is.null(bootstrap_seed) &&
      q==2 && loading_sd==.75 && fixed_sd==10) {
    B <- matrix(predict(fit,type="latent",se.fit=FALSE),ncol=p,byrow=TRUE)
  }
  list(B=B,b=unname(fixef(fit)$cond), theta=unname(o$par[names(o$par)=="theta"]),
       S=S, g=g, nll=o$objective, ok=ok, warnings=warnings, code=o$convergence,
       pd=fit$sdr$pdHess, start=s, bfgs=bfgs)
}

# Use the best solution among the starts that passed all checks.
fit_map <- function(a, q=a$rank, adjusted=TRUE, loading_sd=.75,
                    fixed_sd=if (a$map=="wash") 10 else Inf,
                    cv=FALSE, initial=NULL, bootstrap_seed=NULL, starts=NULL) {
  one <- function(s,bfgs=FALSE) tryCatch(
    fit_once(a,q,s,adjusted,loading_sd,fixed_sd,bfgs,initial,cv,bootstrap_seed),
    error=function(e) list(ok=FALSE,start=s,bfgs=bfgs,warnings=conditionMessage(e)))
  passes <- function(r) vapply(r,function(z) isTRUE(z$ok),logical(1))
  boot <- !is.null(bootstrap_seed)
  if (is.null(starts)) starts <- if (cv || (a$map=="wash" && (!boot || !adjusted))) 6L else 12L
  runs <- vector("list",starts)
  for (s in seq_len(starts)) {
    runs[[s]] <- one(s)
    if (a$map=="wash" && adjusted && !cv && !boot && is.null(initial) &&
        length(runs[[s]]$b) && all(is.finite(c(runs[[s]]$b,runs[[s]]$theta))))
      initial <- runs[[s]]
  }
  if (cv && !any(passes(runs))) runs <- c(runs,lapply(7:18,one))
  if (cv && !any(passes(runs))) runs <- c(runs,lapply(19:24,one,bfgs=TRUE))
  if (boot && a$map=="food" && !any(passes(runs))) runs <- c(runs,lapply(13:18,one,bfgs=TRUE))
  if (!cv && !boot && a$map=="food" && loading_sd>=1.5)
    runs <- c(runs,lapply(13:24,one,bfgs=TRUE))
  good <- which(passes(runs))
  if (!length(good)) {
    print(lapply(runs,function(z) z[c("start","warnings","g","code","pd")]))
    stop("No acceptable solution. Check the inputs and the diagnostics above.")
  }
  best <- good[which.min(vapply(runs[good],function(z) z$nll,numeric(1)))]
  u <- runs[[best]]
  dimnames(u$S) <- list(colnames(a$Y),colnames(a$Y))
  u$passed <- length(good)
  u$attempts <- runs
  u
}

# Integrate over the latent scores for a new record.
pair_prediction <- function(u,x,ij) {
  V <- u$S+diag(nrow(u$S))
  C <- cov2cor(V)
  p <- nrow(V)
  eta <- u$b[seq_len(p)]
  if (length(u$b)==2*p) eta <- eta+x*u$b[p+seq_len(p)]
  z <- eta/sqrt(diag(V))
  both <- apply(ij,1,function(j)
    as.numeric(pmvnorm(upper=z[j],corr=C[j,j],algorithm=Miwa())))
  list(A=pnorm(z[ij[,1]]), B=pnorm(z[ij[,2]]), both=both)
}

# For WASH, hold knowledge present and change the inclusion indicator.
# For food, hold year fixed and change the animal-source food code.
focal <- function(a,u,year=2018) {
  ij <- matrix(a$pair,nrow=1)
  if (a$map=="wash") {
    calculate <- function(x) {
      pr <- pair_prediction(u,x,ij)
      unname(pr$both/pr$A)
    }
    result <- c(no_inclusion=calculate(0), inclusion=calculate(1))
  } else {
    pr <- pair_prediction(u,(year-2018)/10,ij)
    result <- c(with_food=unname(pr$both/pr$A), without_food=unname((pr$B-pr$both)/(1-pr$A)))
  }
  stopifnot(all(is.finite(result)))
  100*result
}
