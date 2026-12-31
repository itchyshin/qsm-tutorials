source("models.R")
source("predictions.R")
args <- commandArgs(TRUE)
if (!length(args)) stop("Supply wash or food.")
a <- read_map(args[1])
settings <- if (a$map=="wash") {
  data.frame(loading=c(.5,.75,.75,.75,1,1.5,2),fixed=c(10,5,10,20,10,10,10))
} else data.frame(loading=c(.5,.75,1,1.5,2,Inf),fixed=Inf)
dir.create("results",showWarnings=FALSE)
fits <- lapply(seq_len(nrow(settings)),function(i)
  fit_map(a,loading_sd=settings$loading[i],fixed_sd=settings$fixed[i]))
saveRDS(fits,paste0("results/",a$map,"-sensitivity.rds"))
reference <- if (a$map=="wash") 3L else 2L
V0 <- fits[[reference]]$S+diag(ncol(a$Y))
summaries <- lapply(fits,function(u) {
  V <- u$S+diag(ncol(a$Y))
  pr <- focal(a,u)
  c(passed=u$passed,attempted=length(u$attempts),pr,
    first_minus_second=unname(pr[1]-pr[2]),
    max_correlation_change=max(abs(cov2cor(V)-cov2cor(V0))),
    max_communality_change=max(abs(1/diag(V)-1/diag(V0))),
    pair_MAE=score_pairs(a,u)$MAE)
})
out <- cbind(settings,do.call(rbind,summaries))
print(out,digits=5)
write.csv(out,paste0("results/",a$map,"-sensitivity.csv"),row.names=FALSE)
