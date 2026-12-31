source('design.R',local=TRUE)
d=read.csv('starts.csv')
d$nll=vapply(seq_len(nrow(d)),function(i){if(d$ok[i]) readRDS(sprintf("res/%02d-%02d.rds",d$k[i],d$s[i]))$nll else Inf},numeric(1))
f=read.csv('fits.csv')
stopifnot(nrow(f)==30,all(f$pass>0))
for (k in 1:30){
 z=d[d$k==k&d$ok,];o=z$s[which.min(z$nll)]
 model=readRDS(sprintf("res/%02d-%02d.rds",k,o))
 h=f$h[k];a=if(h)Y[fold==h,] else Y
 s=sqrt(diag(model$S)+1)
 t=model$b/s
 rho=cov2cor(model$S+diag(p))
 # Plackett identity: integrate the bivariate density over the correlation.
 err=combn(p,2,function(pair){
  i=pair[1];j=pair[2];x=t[i];y=t[j]
  joint=pnorm(x)*pnorm(y)+integrate(function(r) exp(-(x*x+y*y-2*r*x*y)/(2*(1-r*r)))/(2*pi*sqrt(1-r*r)),0,rho[i,j],rel.tol=1e-10)$value
  abs(joint-mean(a[,i]*a[,j]))
 })
 stopifnot(abs(100*mean(err)-f$pair_mae[k])<1e-7)
}
out=read.csv('results.csv')
df=20*(1+0:4)-(0:4)*(-1:3)/2
stopifnot(max(abs(out$aic-(2*out$nll+2*df)))<1e-6,max(abs(out$bic-(2*out$nll+log(2000)*df)))<1e-6)
print(out[,c('r','aic','bic','cv_mae','maxh2','cv_complete')])
