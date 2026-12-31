# A new parametric bootstrap from the fit saved by examples.R.
source("models.R")
source("rotation.R")
args <- commandArgs(TRUE)
if (length(args)!=3) stop("Supply map (wash or food), adjusted or free, and number of datasets.")
a <- read_map(args[1])
stopifnot(args[2] %in% c("adjusted","free"))
adjusted <- args[2]=="adjusted"
B <- as.integer(args[3])
stopifnot(B>=1)
path <- paste0("results/",a$map,"-",args[2])
point <- readRDS(paste0(path,".rds"))
n <- nrow(a$Y)
p <- ncol(a$Y)
q <- a$rank
stopifnot(identical(rownames(point$S),colnames(a$Y)),length(point$b)==p*(1+adjusted))
eta <- outer(rep(1,n),point$b[seq_len(p)])
if (adjusted) eta <- eta+outer(a$x,point$b[p+seq_len(p)])
e <- eigen(point$S,symmetric=TRUE)
L <- sweep(e$vectors[,seq_len(q),drop=FALSE],2,sqrt(pmax(0,e$values[seq_len(q)])),"*")
stopifnot(max(abs(tcrossprod(L)-point$S))<1e-7)

if (adjusted) reference <- rotate_reference(a,point)
if (adjusted && a$map=="food") L <- reference

quantities <- function(u) {
  V <- u$S+diag(p)
  C <- cov2cor(V)
  ij <- which(upper.tri(C),arr.ind=TRUE)
  r <- setNames(C[ij],paste("r",ij[,1],ij[,2],sep="_"))
  h <- setNames(1-1/diag(V),paste0("h2_",seq_len(p)))
  if (!adjusted) return(c(r,h))
  pr <- focal(a,u)
  aligned <- align_loadings(u$S,reference)
  loadings <- setNames(c(aligned),paste("LV",rep(seq_len(q),each=p),seq_len(p),sep="_"))
  result <- c(r,h,pr,first_minus_second=unname(pr[1]-pr[2]),loadings)
  if (a$map=="food") {
    for (year in 2015:2020) {
      pair <- focal(a,u,year)
      result <- c(result,setNames(pair,paste(names(pair),year,sep="_")))
    }
    change <- focal(a,u,2020)-focal(a,u,2015)
    result <- c(result,change_with=unname(change[1]),change_without=unname(change[2]),
                difference_in_changes=unname(change[1]-change[2]))
  }
  result
}
estimate <- quantities(point)
write.csv(data.frame(item=seq_len(p),name=colnames(a$Y)),paste0(path,"-items.csv"),row.names=FALSE)
replicates <- matrix(NA_real_,B,length(estimate),dimnames=list(NULL,names(estimate)))
for (i in seq_len(B)) {
  message("Dataset ",i," of ",B)
  seed <- if (a$map=="wash") {
    if (adjusted) 133000000+i else 134000000+i
  } else if (adjusted) 3098000+i else 930000+i
  set.seed(seed)
  z <- matrix(rnorm(n*q),n,q)
  predictor <- eta+z%*%t(L)
  sim <- a
  sim$Y <- if (a$map=="wash") matrix(rbinom(n*p,1,pnorm(predictor)),n,p) else
    1L*((predictor+matrix(rnorm(n*p),n,p))>0)
  colnames(sim$Y) <- colnames(a$Y)
  initial <- if (a$map=="wash") point else NULL
  u <- fit_map(sim,adjusted=adjusted,initial=initial,bootstrap_seed=seed)
  u$generated <- sim$Y
  replicates[i,] <- quantities(u)
  saveRDS(u,sprintf("%s-bootstrap-%04d.rds",path,i))
}
write.csv(replicates,paste0(path,"-replicates.csv"),row.names=FALSE)
if (B>=1000) {
  bounds <- t(apply(replicates,2,quantile,probs=c(.025,.975)))
  out <- data.frame(quantity=names(estimate),estimate=estimate,lower=bounds[,1],upper=bounds[,2])
  write.csv(out,paste0(path,"-intervals.csv"),row.names=FALSE)
} else message("Use this short run to check the calculations. We used 1,000 datasets for intervals.")
