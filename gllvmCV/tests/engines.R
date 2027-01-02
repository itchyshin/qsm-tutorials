# Rscript --vanilla tests/engines.R glmmTMB  (or gllvmTMB or gllvm)
library(gllvmCV)
eng <- match.arg(commandArgs(TRUE)[1],c("glmmTMB","gllvmTMB","gllvm"))
d <- read.csv(system.file("extdata","forest-rank.csv",package="gllvmCV"),row.names=1)
items <- names(d)[-1]
y <- as.matrix(d[items])
x <- d["programme"]
ids <- setNames(1+seq_len(nrow(y))%%5,rownames(y))
long <- data.frame(study=factor(rep(rownames(y),6)),programme=rep(d$programme,6),
                   item=factor(rep(items,each=nrow(y)),levels=items),y=c(y))
for (link in c("probit","logit")) for (p in if(eng=="gllvm") "none" else c("none","both")) {
  set.seed(71)
  prior <- NULL
  if (eng=="glmmTMB") {
    if (p=="both") prior <- rbind(
      data.frame(prior="normal(0,10)",class="fixef",coef=colnames(model.matrix(~0+item+item:programme,long))),
      data.frame(prior="normal(0,0.75)",class="ranef",coef="study"))
    m <- glmmTMB::glmmTMB(y~0+item+item:programme+rr(0+item|study,d=1),
      family=binomial(link),data=long,priors=prior,
      control=glmmTMB::glmmTMBControl(optCtrl=list(iter.max=3000,eval.max=6000,rel.tol=1e-11)))
  } else if(eng=="gllvmTMB") {
    a <- long[order(long$study,long$item),]
    names(a)[3:4] <- c("trait","value")
    if(p=="both") prior <- data.frame(prior=c(rep("normal(0,2)",6),"ridge(0.25)"),
      class=c(rep("fixef",6),"loading"),coef=c(paste0("trait",items,":programme"),"all"),
      dpar="mu",scale=c(rep("link",6),"loading_coef"))
    m <- gllvmTMB::gllvmTMB(value~0+trait+trait:programme+latent(0+trait|study,d=1,unique=FALSE),
      data=a,trait="trait",unit="study",family=binomial(link),
      control=gllvmTMB::gllvmTMBcontrol(aghq=FALSE,n_init=2,se=TRUE,priors=prior))
  } else {
    m <- gllvm::gllvm(y=y,X=x,formula=~programme,family="binomial",num.lv=1,
                      method="LA",link=link,seed=71,scale.X=FALSE)
  }
  z <- cv_gllvm(m,ranks=0:1,fold_id=ids,seed=71,order=1:2,ic=TRUE)
  print(z)
  info <- z$information
  stopifnot(all(info$eligible==(p=="none")))
  if (p=="none") stopifnot(all(info$df==c(12,18)),all(info$n==240),
    abs(info$AIC[2]-AIC(m))<1e-4,abs(info$BIC[2]-BIC(m)+log(6)*18)<1e-4)
  else stopifnot(all(is.na(info$BIC)),all(is.na(info$AIC)))
  if(nzchar(Sys.getenv("CV_OUT"))) saveRDS(z,file.path(Sys.getenv("CV_OUT"),
    paste0(paste(eng,link,1,p,sep="_"),".rds")))
  stopifnot(all(z$diagnostics$passed),nrow(z$scores)==210,
            (z$penalty=="none")== (p=="none"),z$link==link,
            all(is.finite(z$summary$brier)),all(is.finite(z$summary$mae_pp)))
}
