source('design.R',local=TRUE)
d=read.csv('starts.csv');f=read.csv('fits.csv')
d$nll=vapply(seq_len(nrow(d)),function(i){if(d$ok[i]) readRDS(sprintf("res/%02d-%02d.rds",d$k[i],d$s[i]))$nll else Inf},numeric(1))
b=rep(NA_real_,30)
for(k in which(f$h>0 & f$pass>0)){
 z=d[d$k==k&d$ok,];o=z$s[which.min(z$nll)]
 model=readRDS(sprintf("res/%02d-%02d.rds",k,o))
 a=Y[fold==f$h[k],]
 t=model$b/sqrt(diag(model$S)+1);rho=cov2cor(model$S+diag(p))
 v=combn(p,2,function(pair){
  i=pair[1];j=pair[2];x=t[i];y=t[j]
  J=pnorm(x)*pnorm(y)+integrate(function(r) exp(-(x*x+y*y-2*r*x*y)/(2*(1-r*r)))/(2*pi*sqrt(1-r*r)),0,rho[i,j],rel.tol=1e-10)$value
  pr=c(J,pnorm(x)-J,pnorm(y)-J,1-pnorm(x)-pnorm(y)+J)
  idx=4-2*a[,i]-a[,j]
  val=1+sum(pr^2)-2*mean(pr[idx])
  if(i==1 && j==2)stopifnot(abs(val-mean(rowSums(sweep(diag(4)[idx,],2,pr)^2)))<1e-9)
  stopifnot(min(pr)> -1e-8,abs(sum(pr)-1)<1e-9)
  c(val,abs(J-mean(a[,i]*a[,j])))
 })
 stopifnot(abs(mean(v[2,])*100-f$pair_mae[k])<1e-7)
 b[k]=mean(v[1,])
}
write.csv(data.frame(r=0:4,brier=as.vector(tapply(b[f$h>0],f$r[f$h>0],mean))),"brier.csv",row.names=F)
