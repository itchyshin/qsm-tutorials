diagnose=function(y,z,tgt,training=y){
 p=ncol(y);n=nrow(y)
 ij=which(upper.tri(diag(p)),arr.ind=T);i=ij[,1];j=ij[,2]
 freq=as.numeric(table(apply(training,1,paste0,collapse='')))
 sat=sum(freq*log(nrow(training)/freq))
 kl=function(x,y)sum(ifelse(x>0,x*log(x/y),0))
 bvn=function(x,y,r){
  sigma=sqrt(1-r*r)
  breaks=c(-12,x)
  if(abs(r)>1e-6){
   transition=(y+c(-8,0,8)*sigma)/r
   breaks=sort(c(breaks, transition[transition> -12 & transition<x]))
  }
  sum(vapply(seq_len(length(breaks)-1),function(k)
   integrate(function(t)dnorm(t)*pnorm((y-r*t)/sigma),
     breaks[k],breaks[k+1],rel.tol=1e-10,abs.tol=1e-12)$value,numeric(1)))
 }
 pairs=function(P,J)cbind(J,P[i]-J,P[j]-J,1-P[i]-P[j]+J)
 M=colMeans(training);s=sqrt(diag(z$S)+1);eta=z$b/s;rho=cov2cor(z$S+diag(p))[ij];P=pnorm(eta)
 J=mapply(bvn,eta[i],eta[j],rho)
 yj=(crossprod(y)/n)[ij]
 obs=pairs(M,(crossprod(training)/nrow(training))[ij]);fit=pairs(P,J)
 stopifnot(max(abs(fit[,1]+fit[,2]-P[i]))<1e-10,min(fit)> -1e-9,all(is.finite(fit)))
 K=max(sapply(1:nrow(ij),function(k)kl(obs[k,],fit[k,])))
 T=tcrossprod(tgt$L)
 Tj=mapply(bvn,qnorm(tgt$p[i]),qnorm(tgt$p[j]),cov2cor(T+diag(p))[ij])
 c(saturated=sat,slack=z$nll-sat,pair_excess=sat+nrow(training)*K-z$nll,prevalence_mae=100*mean(abs(colMeans(y)-P)),maxprev=100*max(abs(colMeans(y)-P)),pair_mae=100*mean(abs(yj-J)),popprev=100*mean(abs(P-tgt$p)),popjoint=100*mean(abs(J-Tj)),matrixrank=sum(eigen(z$S,symmetric=TRUE,only.values=TRUE)$values>1e-8))
}
