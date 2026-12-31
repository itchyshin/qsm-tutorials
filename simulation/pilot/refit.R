# One unpenalised pilot dataset per call. Run from the pilot folder.
args=commandArgs(TRUE)
stopifnot(length(args)==1)
id=as.integer(args)
source("design.R")
stopifnot(id %in% cells$id)
grid=grid[grid$id==id,]
options(glmmTMB.cores=1)
library(glmmTMB)
out=paste0("refit-",id)
if (!dir.create(out)) stop("Output folder already exists.")
setwd(out)
capture.output(sessionInfo(),file="versions.txt")
fit=function(i,s){
 m=grid[i,];r=m$r
 a=data[[m$id]];y=a$y[a$group!=m$fold,,drop=FALSE]
 n=nrow(y);p=ncol(y)
 d=data.frame(value=c(y),unit=factor(rep(seq_len(n),p)),trait=factor(rep(seq_len(p),each=n)))
 set.seed(12345+100*r+s)
 th=rnorm(p*r-r*(r-1)/2,sd=.35)
 b=qnorm(pmin(.999,pmax(.001,colMeans(y))))
 if(s>1)b=b+rnorm(p,sd=.15)
 pr=NULL
 w=character()
 f=withCallingHandlers(glmmTMB(value~0+trait+rr(0+trait|unit,d=r),data=d,family=binomial("probit"),start=list(beta=b,theta=th),priors=pr,control=if(s>6) glmmTMBControl(optimizer=optim,optArgs=list(method="BFGS"),optCtrl=list(maxit=4000,reltol=1e-13)) else glmmTMBControl(optCtrl=list(iter.max=3000,eval.max=6000,rel.tol=1e-11))),warning=function(e){w<<-c(w,conditionMessage(e));invokeRestart("muffleWarning")})
 o=f$fit;g=max(abs(f$obj$gr(o$par)));S=as.matrix(VarCorr(f)$cond$unit)
 ok=!length(w)&&isTRUE(f$sdr$pdHess)&&o$convergence==0&&g<=.001&&all(is.finite(c(o$par,o$objective,S,g)))
 list(b=unname(fixef(f)$cond),S=matrix(S,p,p),g=g,nll=o$objective,ok=ok,w=w,pd=f$sdr$pdHess,code=o$convergence,k=length(o$par))
}

l=list()
logs=list()
for(u in seq_len(nrow(grid))){
 for(batch in 0:1){
  svec=1:6+6*batch
  trial=lapply(svec,function(s)tryCatch(fit(u,s),error=function(e)list(ok=FALSE,w=conditionMessage(e))))
  logs[[length(logs)+1]]=data.frame(grid[rep(u,6),],start=svec,
     ok=sapply(trial,function(x)x$ok),nll=sapply(trial,function(x)if(length(x$nll)) x$nll else NA_real_))
  if(any(sapply(trial,function(x)x$ok))) break
 }
 l=c(l,trial)
}
write.csv(do.call(rbind,logs),"starts.csv",row.names=FALSE)
d=grid[rep(1:nrow(grid),each=6),];d$start=rep(1:6,nrow(grid))
for(j in c("nll","g","code","ok","pd","k","sec"))d[[j]]=sapply(l,function(z)if(length(z[[j]]))z[[j]] else NA)
d$warning=sapply(l,function(z)paste(z$w,collapse=" | "))
ok=with(d,!nzchar(warning)&code==0&is.finite(nll)&is.finite(g)&g<=.001&pd)
stopifnot(!anyNA(ok),all(ok==d$ok),all(with(d[ok,], k==12+12*r-r*(r-1)/2)))

pair=which(upper.tri(diag(12)),arr.ind=T)
i=pair[,1];j=pair[,2]
states=function(p,u)cbind(u,p[i]-u,p[j]-u,1-p[i]-p[j]+u)
bv=function(x,y,r){
 if(abs(r)<1e-13)return(pnorm(x)*pnorm(y))
 pnorm(x)*pnorm(y)+integrate(function(t)exp(-(x^2+y^2-2*x*y*sin(t))/(2*cos(t)^2))/(2*pi),0,asin(r),rel.tol=1e-10,abs.tol=1e-12)$value
}
calc=function(z){
 sig=sqrt(1+diag(z$S))
 e=z$b/sig
 rho=(z$S/outer(sig,sig))[pair]
 joint=mapply(bv,e[i],e[j],rho)
 P=states(pnorm(e),joint)
 stopifnot(min(P)> -1e-9,max(P)<1+1e-9,max(abs(rowSums(P)-1))<1e-10)
 list(P=P,rho=rho,h2=1-sig^-2)
}
metrics=function(ob,fit){
 c(mae=mean(abs(ob[,1]-fit[,1]))*100,brier=mean(1+rowSums(fit^2-2*fit*ob)))
}
truth=lapply(data,function(a)calc(list(S=tcrossprod(a$L),b=qnorm(a$p)*sqrt(1.64))))
for(u in truth)stopifnot(max(abs(u$h2-.64/1.64))<1e-10,all(abs(u$rho-.64/1.64)<1e-10|u$rho==0))
out=grid
for(k in c("count","index","mae","brier","aic","bic","rerror","herror"))out[[k]]=NA_real_
for(h in 1:nrow(grid)){
 g=grid[h,];a=data[[g$id]];t=truth[[g$id]]
 ix=(h-1)*6+1:6;ix=ix[d$ok[ix]]
 out$count[h]=length(ix)
 if(!length(ix))next
 win=ix[which.min(d$nll[ix])];out$index[h]=win
 fit=calc(l[[win]])
 if(!g$fold){
  obs=t$P
  out$rerror[h]=mean(abs(fit$rho-t$rho));out$herror[h]=mean(abs(fit$h2-t$h2))
  if(!g$pen){
   out$aic[h]=2*d$nll[win]+2*d$k[win]
   out$bic[h]=2*d$nll[win]+log(nrow(a$y))*d$k[win]
  }
 }else{
  y=a$y[a$group==g$fold,,drop=FALSE]
  obs=states(colMeans(y),colMeans(y[,i]*y[,j]))
 }
 out[h,c("mae","brier")]=as.list(metrics(obs,fit$P))
}
out$nll=d$nll[out$index]
out$maxh2=sapply(out$index,function(i)if (is.na(i)) NA_real_ else 1-1/(1+max(diag(l[[i]]$S))))
out$index=NULL
write.csv(out,'fits.csv',row.names=FALSE)
print(with(out,table(pen,r,fold==0,count>0)))
full=out[out$fold==0,]
for(metric in c("mae","brier"))full[[paste0('cv',metric)]]=sapply(which(!out$fold),function(u)mean(out[[metric]][u+4*(1:5)]))
write.csv(full,"candidate.csv",row.names=FALSE)
sel=do.call(rbind,lapply(split(full,list(full$id,full$pen)),function(a){
 choice=function(x)if(anyNA(x))NA_integer_ else a$r[which.min(x)]
 data.frame(cells[a$id[1],],pen=a$pen[1],aic=choice(a$aic),bic=choice(a$bic),mae=choice(a$cvmae),brier=choice(a$cvbrier))
}))
print(sel)
write.csv(sel,"choices.csv",row.names=FALSE)
