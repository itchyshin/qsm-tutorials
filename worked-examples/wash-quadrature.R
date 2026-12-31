# Optional. Requires a development version of gllvmTMB with the controls below.
source("models.R")
library(gllvmTMB)
needed <- c("aghq","laplace_auto_refit","aghq_n_adapt","aghq_multistart",
            "loading_ridge","fixed_effect_priors","svd_start")
missing_controls <- setdiff(needed,names(formals(gllvmTMB::gllvmTMBcontrol)))
if (length(missing_controls)) stop("Missing controls: ",paste(missing_controls,collapse=", "))
a <- read_map("wash")
point <- readRDS("results/wash-adjusted.rds")
args <- commandArgs(TRUE)
stopifnot(length(args)==1,args[1] %in% c("0","9","15","pilot"))
metrics <- function(u) {
  V <- u$S+diag(21)
  R <- cov2cor(V)
  ij <- which(upper.tri(R),arr.ind=TRUE)
  c(setNames(1-1/diag(V),paste0("h2_",1:21)),
    setNames(R[ij],paste("r",ij[,1],ij[,2],sep="_")),focal(a,u))
}
refit <- function(Y,k) {
  d <- data.frame(value=c(Y),x=rep(a$x,21),trait=factor(rep(1:21,each=463)),
                  unit=factor(rep(1:463,21)))
  pr <- data.frame(coefficient=colnames(model.matrix(~0+trait+trait:x,d)),mean=0,sd=10)
  set.seed(553)
  f <- gllvmTMB(value~0+trait+trait:x+latent(0+trait|unit,d=2,unique=FALSE),
                data=d,trait="trait",unit="unit",family=binomial("probit"),
                control=gllvmTMBcontrol(aghq=if(k==0) FALSE else k,laplace_auto_refit=FALSE,
                loading_ridge=.75,n_init=1L,svd_start=FALSE,aghq_n_adapt=150L,
                aghq_multistart=TRUE,fixed_effect_priors=pr,se=TRUE))
  spec <- f$fixed_effect_priors$specification
  stopifnot(nrow(spec)==42,all(spec$sd==10),all(spec$mean==0),f$control$loading_ridge==.75)
  u <- list(S=tcrossprod(f$report$Lambda_B),b=unname(f$opt$par[names(f$opt$par)=="b_fix"]))
  stopifnot(length(u$b)==42,all(dim(u$S)==21))
  ok <- isTRUE(f$fit_health$pd_hessian) && if (k==0) isTRUE(f$opt$convergence==0) else
    isTRUE(f$aghq$used) && isTRUE(f$aghq$k==k) && isTRUE(f$aghq$converged) &&
    isTRUE(is.finite(f$aghq$grad_max) && f$aghq$grad_max<=.001)
  list(ok=ok,values=metrics(u),diagnostics=f$aghq[c("used","k","converged","grad_max","stop_reason")],
       pd=f$fit_health$pd_hessian,code=f$opt$convergence,version=as.character(packageVersion("gllvmTMB")))
}
truth <- metrics(point)
if (args[1]!="pilot") {
  k <- as.integer(args[1])
  result <- refit(a$Y,k)
  prefix <- paste0("results/wash-quadrature-",k)
  saveRDS(result,paste0(prefix,".rds"))
  print(result$diagnostics)
  if (!isTRUE(result$ok)) stop("Check the saved diagnostics.")
  comparison <- data.frame(term=names(truth),glmmTMB=truth,gllvmTMB=result$values)
  write.csv(comparison,paste0(prefix,".csv"),row.names=FALSE)
  print(tail(comparison,2))
} else {
  set.seed(844117)
  ids <- sort(sample(1000,64))
  runs <- lapply(ids,function(i) {
    u <- readRDS(sprintf("results/wash-adjusted-bootstrap-%04d.rds",i))
    stopifnot(all(dim(u$generated)==c(463,21)),length(u$generated)==463*21)
    check <- tryCatch(refit(u$generated,9L),error=function(e) list(ok=FALSE,error=conditionMessage(e)))
    list(id=i,laplace=metrics(u),check=check)
  })
  saveRDS(runs,"results/wash-quadrature-pilot.rds")
  eligible <- vapply(runs,function(x) isTRUE(x$check$ok),logical(1))
  print(table(eligible))
  if (!any(eligible)) stop("No paired results passed the numerical checks.")
  A <- do.call(rbind,lapply(runs[eligible],function(x) x$laplace-truth))
  B <- do.call(rbind,lapply(runs[eligible],function(x) x$check$values-truth))
  errors <- data.frame(term=names(truth),generating=truth,Laplace_bias=colMeans(A),
                       AGHQ_bias=colMeans(B),Laplace_RMSE=sqrt(colMeans(A^2)),
                       AGHQ_RMSE=sqrt(colMeans(B^2)))
  write.csv(errors,"results/wash-quadrature-pilot.csv",row.names=FALSE)
  print(errors[11,])
}
