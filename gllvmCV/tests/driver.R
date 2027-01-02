# Run from gllvmCV in a fresh R session.
library(gllvmCV)
if (requireNamespace("glmmTMB",quietly=TRUE)) {
library(glmmTMB)
d <- read.csv(system.file("extdata","forest-rank.csv",package="gllvmCV"))
items <- names(d)[3:8]
long <- data.frame(y=c(as.matrix(d[items])), study=factor(rep(d$study,6)),
  item=factor(rep(items,each=nrow(d)),levels=items), programme=rep(d$programme,6))
mod <- glmmTMB(y ~ 0 + item + item:programme + rr(0 + item | study,d=1),
               family=binomial("probit"), data=long)
set.seed(12)
before <- .Random.seed
s <- lapply(1:4,function(i) items[1:i])
z <- cv_gllvm(mod, ranks=0:1, folds=3, repeats=2, sets=s,seed=71,ic=TRUE)
stopifnot(identical(before,.Random.seed),all(z$diagnostics$passed),
          nrow(z$diagnostics)==12,nrow(z$scores)==48,
          all(is.finite(z$summary$mae_pp)),all(is.finite(z$summary$brier)),
          !identical(z$fold_id[,1],z$fold_id[,2]))
again <- cv_gllvm(mod,ranks=0,fold_id=z$fold_id[240:1,],sets=s,seed=71)
stopifnot(identical(z$fold_id,again$fold_id),
          isTRUE(all.equal(z$summary[1:4,],again$summary)))
for(k in c(4,6)) {
  id <- setNames(1+seq_len(240)%%k,d$study)
  id[1:8] <- 1
  x <- cv_gllvm(mod,ranks=0,fold_id=id)
  stopifnot(all(x$diagnostics$passed),nrow(x$diagnostics)==k,
    abs(x$summary$brier-weighted.mean(x$scores$brier,x$scores$n))<1e-12,
    abs(x$summary$mae_pp-mean(x$scores$mae_pp))<1e-12)
}
fails <- function(x) inherits(try(x,silent=TRUE),"try-error")
stopifnot(fails(cv_gllvm(mod,fold_id=unname(id))),fails(cv_gllvm(mod,folds=1)),
          fails(cv_gllvm(mod,fold_id=id[-1])),fails(cv_gllvm(mod,ranks=c(1,1))))
bad <- mod
bad$frame$y[bad$frame$item=="survival"] <- 0
b <- suppressWarnings(cv_gllvm(bad,folds=3))
stopifnot(!any(b$diagnostics$passed),all(is.na(b$summary$mae_pp)),
          all(is.na(b$summary$brier)),all(grepl("survival",b$diagnostics$message)))
# Ensure an unsuccessful retry is not lost when the refit throws.
local({
  real <- getFromNamespace(".glmm_spec","gllvmCV")
  .glmm_spec <- function(...) {
    a <- real(...)
    a$fit <- function(...) { warning("Retrying with test optimiser"); stop("test failure") }
    a
  }
  f <- cv_gllvm
  environment(f) <- list2env(list(.glmm_spec=.glmm_spec), parent=environment(f))
  failed <- suppressWarnings(f(mod,ranks=0,folds=2,ic=TRUE))
  stopifnot(failed$information$retry,!failed$information$eligible,is.na(failed$information$BIC),all(failed$diagnostics$retry),!any(failed$diagnostics$passed))
})

info <- z$information
stopifnot(all(info$eligible),all(info$n==240),all(info$df==c(12,18)),
          abs(info$AIC[2]-AIC(mod))<1e-4,
          max(abs(info$BIC+2*info$logLik-log(240)*info$df))<1e-8)
cells <- cv_gllvm(mod,ranks=1,folds=3,ic=TRUE,bic_n="cells",seed=71)
stopifnot(abs(cells$information$BIC-BIC(mod))<1e-4)
pen <- update(mod,priors=data.frame(prior="normal(0,0.75)",class="ranef",coef="study"))
p <- cv_gllvm(pen,ranks=0:1,folds=3,ic=TRUE)
stopifnot(all(!p$information$eligible),all(is.na(p$information$AIC)),all(is.na(p$information$BIC)))

# Compare the two ranks on identical records, allowing six starts per fold.
multi <- cv_gllvm(pen, ranks=0:1, folds=2, qsm_starts=TRUE, ic=TRUE)
stopifnot(all(multi$diagnostics$passed),all(multi$diagnostics$starts %in% c(6,18,24)),
          all(multi$diagnostics$selected <= multi$diagnostics$starts),
          all(is.na(multi$information$AIC)), all(is.finite(multi$summary$brier)),
          fails(cv_gllvm(structure(list(),class="gllvm"),qsm_starts=TRUE)))
}
