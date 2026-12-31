source("models.R")
args <- commandArgs(TRUE)
if (!length(args)) stop("Supply wash or food and, optionally, free to omit the predictor.")
a <- read_map(args[1])
adjusted <- length(args)==1
if (!adjusted) stopifnot(identical(args[2],"free"))
dir.create("results",showWarnings=FALSE)
starts <- if (a$map=="wash") { if (adjusted) 6L else 3L } else { if (adjusted) 30L else 12L }
initial <- if (!adjusted && a$map=="wash") readRDS("results/wash-adjusted.rds") else NULL
u <- fit_map(a,adjusted=adjusted,starts=starts,initial=initial)
path <- paste0("results/",a$map,if(adjusted) "-adjusted" else "-free",".rds")
saveRDS(u,path)
print(c(passed=u$passed,attempted=length(u$attempts),selected=u$start))
V <- u$S+diag(ncol(a$Y))
print(round(cov2cor(V),3))
print(round(1-1/diag(V),3))
if (adjusted) {
  if (a$map=="wash") print(focal(a,u))
  if (a$map=="food") print(data.frame(year=2015:2020,
    t(vapply(2015:2020,function(year) focal(a,u,year),numeric(2)))))
}
