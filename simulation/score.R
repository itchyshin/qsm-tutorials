source('design.R',local=TRUE);source('bounds.R',local=TRUE)
stopifnot(identical(readRDS("data.rds"),list(Y=Y,L=L,fold=fold,target=target)))
l=lapply(list.files("res",pattern="rds$",full.names=TRUE),readRDS)
getfield=function(x,j)if(length(x[[j]]))x[[j]] else NA
d=as.data.frame(lapply(setNames(c('k','s','ok','nll','df','g','sec','code','pd','logLik'),c('k','s','ok','nll','df','g','sec','code','pd','logLik')),function(j)sapply(l,getfield,j=j)))
d$warning=sapply(l,function(z)paste(z$w,collapse=" | "))
d$r=grid$r[d$k];d$h=grid$h[d$k]
write.csv(d,"starts.csv",row.names=FALSE)
stopifnot(all(table(d$k[d$s<=6])==6),length(unique(d$k))==30,
 all(abs(d$nll[d$ok]+d$logLik[d$ok])<1e-6),!anyDuplicated(d[,1:2]),
 all(with(subset(d,ok),g<=.001&pd&!nzchar(warning)&code==0&df==p+p*r-r*(r-1)/2)))
metric=function(k){
 ids=which(d$k==k);a=ids[d$ok[ids]];m=grid[k,]
 stopifnot(length(ids)==if(any(d$ok[ids]&d$s[ids]<=6))6 else 12)
 info=c(attempts=length(ids),first=sum(d$ok[ids]&d$s[ids]<=6),pass=length(a))
 if(!length(a))return(info)
 z=l[[a[which.min(d$nll[a])]]]
 tr=Y[fold!=m$h,];obs=if(m$h==0)Y else Y[fold==m$h,]
 w=diagnose(obs,z,list(L=L,p=target),tr)
 if(m$r==0)stopifnot(abs(z$nll+sum(dbinom(tr,1,rep(colMeans(tr),each=nrow(tr)),log=TRUE)))<1e-4,max(abs(pnorm(z$b)-colMeans(tr)))<1e-4)
 c(info,nll=z$nll,df=z$df,maxlen=sqrt(max(diag(z$S))),maxh2=1-1/(1+max(diag(z$S))),spread=diff(range(d$nll[a])),w)
}
u=lapply(1:30,metric);nm=unique(unlist(lapply(u,names)))
fits=cbind(grid,t(vapply(u,function(z)z[nm],numeric(length(nm)))))
names(fits)=c("r","h",nm)
write.csv(fits,"fits.csv",row.names=FALSE)
f=subset(fits,h==0)
f$aic=2*f$nll+2*f$df;f$bic=2*f$nll+log(n)*f$df
f$cv_mae=sapply(0:4,function(j)mean(fits$pair_mae[fits$r==j&fits$h>0]))
f$cv_complete=sapply(0:4,function(j)sum(fits$pass[fits$r==j&fits$h>0]>0))
write.csv(f,"results.csv",row.names=FALSE)
print(f,digits=6)
print(with(fits,table(r,pass>0)));print(with(fits,table(r,first>0)))
