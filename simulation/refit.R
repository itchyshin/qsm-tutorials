# One dataset per call. The archived results are never overwritten.
args=commandArgs(TRUE)
stopifnot(length(args)==1L)
id=as.integer(args)
source("design.R")
stopifnot(id %in% ids)
options(glmmTMB.cores=1)
library(glmmTMB)
out=paste0("refit-",id)
if (!dir.create(out)) stop("Choose a fresh output directory by moving the existing folder.")
scripts=c("design.R","bounds.R","score.R","brier.R","independent.R")
stopifnot(all(file.copy(scripts,out)))
setwd(out)
dir.create("res")
writeLines(as.character(id),"id.txt")
saveRDS(make(id),"data.rds")
source("design.R")
capture.output(sessionInfo(),file="versions.txt")
one=function(k,s){
 r=grid$r[k];h=grid$h[k];y=Y[fold!=h,,drop=FALSE];N=nrow(y)
 set.seed(8000000L+id*1000L+r*20L+s)
 init=list(beta=qnorm(colMeans(y)))
 if(r>0)init$theta=rnorm(p*r-r*(r-1)/2,sd=.35)
 if(s>1)init$beta=init$beta+rnorm(p,sd=.15)
 d=data.frame(value=c(y),unit=factor(rep(seq_len(N),p)),trait=factor(rep(seq_len(p),each=N)))
 form=if(r>0)value~0+trait+rr(0+trait|unit,d=r) else value~0+trait
 ctrl=if(s<=6)glmmTMBControl(optCtrl=list(iter.max=3000,eval.max=6000,rel.tol=1e-11)) else glmmTMBControl(optimizer=optim,optArgs=list(method='BFGS'),optCtrl=list(maxit=4000,reltol=1e-13))
 w=character()
 fit=withCallingHandlers(glmmTMB(form,data=d,family=binomial('probit'),start=init,control=ctrl),warning=function(e){w<<-c(w,conditionMessage(e));invokeRestart('muffleWarning')})
 o=fit$fit
 g=max(abs(fit$obj$gr(o$par)))
 S=if(r>0)matrix(as.matrix(VarCorr(fit)$cond$unit),p,p) else matrix(0,p,p)
 ok=!length(w)&&isTRUE(fit$sdr$pdHess)&&o$convergence==0&&g<=.001&&all(is.finite(c(o$par,o$objective,S,g)))
 list(k=k,s=s,b=unname(fixef(fit)$cond),S=S,g=g,nll=o$objective,ok=ok,w=w,pd=fit$sdr$pdHess,code=o$convergence,df=length(o$par),theta=o$par,logLik=as.numeric(logLik(fit)))
}
path=function(k,s)sprintf('res/%02d-%02d.rds',k,s)
job=function(i){
 k=1+(i-1)%%30;s=1+(i-1)%/%30
 file=path(k,s);if(file.exists(file))return(readRDS(file)$ok)
 start=proc.time()[3]
 z=tryCatch(one(k,s),error=function(e)list(k=k,s=s,ok=F,w=conditionMessage(e)))
 z$sec=unname(proc.time()[3]-start);saveRDS(z,paste0(file,'.tmp'));stopifnot(file.rename(paste0(file,'.tmp'),file))
 z$ok
}

# Six starts for each rank and fold. Retry only if none passed.
for (k in 1:30) {
  pass=vapply(k+30*(0:5),job,logical(1))
  if (!any(pass)) invisible(lapply(k+30*(6:11),job))
}
source("score.R")
source("brier.R")
f$brier=b
write.csv(f,"fits.csv",row.names=FALSE)
if(all(f$pass>0)) source("independent.R")
 tr=tcrossprod(L)
 targetR=cov2cor(tr+diag(20))
 targetH=diag(tr)/(1+diag(tr))
 out=do.call(rbind,lapply(1:5,function(k){
  if(!f$pass[k])return(data.frame(rank=k-1,errR=NA,errH=NA))
  vals=lapply(1:f$attempts[k],function(s)readRDS(sprintf("res/%02d-%02d.rds",k,s)))
  v=vals[[which.min(vapply(vals,function(z)if(z$ok) z$nll else Inf,numeric(1)))]]
  S=v$S
  data.frame(rank=k-1,errR=mean(abs((cov2cor(S+diag(20))-targetR)[upper.tri(S)])),errH=mean(abs(diag(S)/(1+diag(S))-targetH)))
 }))
 write.csv(out,'latent.csv',row.names=F)
