# Run from the simulation folder. This uses only base R and the supplied CSVs.
source("design.R")
m=read.csv("manifest.csv")
a=read.csv("starts.csv")
f=read.csv("fits.csv")
s=read.csv("scores.csv")
d=read.csv("final-diagnostics.csv")
failed=read.csv("final-failures.csv")
stopifnot(setequal(ids,m$id), all(m$seed==7310000+m$id), all(m$fold==7410000+m$id),
          nrow(a)==54780, sum(a$ok)==37155, nrow(f)==9000, !anyDuplicated(f[c("id","r","h")]),
          all(f$attempts==ifelse(f$first>0,6,12)), sum(f$first==0)==130,
          !anyDuplicated(a[c("id","k","s")]), all(a$k==1+a$r+5*a$h),
          all(f$slack>=-1e-6,na.rm=TRUE), all(f$pair_excess<=1e-6,na.rm=TRUE))
key=function(x) (match(x$id,m$id)-1)*30+1+x$r+5*x$h
stopifnot(all(key(f)==1:9000),all(tabulate(key(a))==f$attempts),
          all(tabulate(key(a[a$ok,]))==f$pass),sum(f$pass==0)==2)
bad=f[f$pass==0,]
stopifnot(all(bad$id==failed$id),all(bad$r==failed$rank),all(bad$h==failed$fold))
print(bad[c("id","r","h")])
above=f$r>f$id%/%1000
extreme=f$maxh2>0.99 & f$pass>0
stopifnot(sum(extreme)==852,all(above[extreme]),sum(extreme & f$h==0)==146,
          sum(above & f$pass>0)==3598)
print(table(full=f$h==0,extreme))
# Each column of the following matrices represents the five folds of one candidate.
held=f[f$h!=0,]
held=held[order(match(held$id,m$id),held$r,held$h),]
avg=function(x)colMeans(matrix(x,5))
z=f[f$h==0,]
stopifnot(all(z$df==20+20*z$r-z$r*(z$r-1)/2))
v=data.frame(id=z$id,r=z$r,AIC=2*(z$nll+z$df),BIC=2*z$nll+log(2000)*z$df,
             MAE=avg(held$pair_mae),Brier=avg(held$brier))
checks=function(x,y)stopifnot(isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=1e-8)))
checks(v$id,s$id)
checks(v$r,s$r)
checks(v$AIC,s$aic)
checks(v$BIC,s$bic)
checks(v$MAE,s$cv_mae)
checks(v$Brier,s$brier)
checks(s$cv_complete,5*avg(held$pass>0))
metrics=names(v)[3:6]
select=function(x){
  stopifnot(!anyNA(x),sum(x==min(x))==1)
  which.min(x)-1
}
eligible=v[!v$id%in%bad$id,]
choices=do.call(rbind,lapply(split(eligible,eligible$id),function(u){
 stopifnot(all(u$r==0:4))
 data.frame(id=u$id[1],truth=u$id[1]%/%1000,as.list(vapply(u[metrics],select,numeric(1))))
}))
record=read.csv("final-choices.csv")
record=record[match(choices$id,record$id),]
for(n in names(choices)) checks(choices[[n]],record[[n]])
agree=function(columns)apply(choices[columns],1,function(x)length(unique(x))==1)
checks(agree(metrics[1:3]),record$agree3)
checks(agree(metrics),record$agree4)
correct=choices[metrics]==choices$truth
print(rowsum(1*correct,choices$truth))
print(colSums(correct))
print(c(three=sum(record$agree3),four=sum(record$agree4)))
print(aggregate(cbind(errR,errH)~sign(delta),d,mean))
recovery=read.csv("final-recovery.csv")
paired=read.csv("final-paired.csv")
for(q in 0:3){
 ix=choices$truth==q | q==0
 w=recovery[recovery$truth==q,]
 checks(w$k,colSums(correct[ix,w$criterion]))
 checks(w$n,rep(sum(ix),4))
 checks(w$p,w$k/w$n)
 checks(w$mcse,sqrt(w$p*(1-w$p)/w$n))
 for(i in which(paired$truth==q)){
   x=paired$first[i]
   y=paired$second[i]
   difference=correct[ix,x]-correct[ix,y]
   checks(mean(difference),paired$difference[i])
   checks(sd(difference)/sqrt(sum(ix)),paired$mcse[i])
   checks(sum(choices[ix,x]==choices[ix,y]),paired$agree[i])
 }
}
# This preliminary example had a different design. Keep it separate.
source("pilot/design.R")
u=read.csv("pilot/diagnostics.csv")
p=read.csv("pilot/choices.csv")
stopifnot(nrow(u)==288,sum(u$maxh2>.99)==227,sum(p$aic==4)==12,
 sum(p$bic==4)==11,sum(p$mae==1)==10,sum(p$mae==2)==2)
for(id in p$id){
 a=u[u$id==id,]
 t=a[a$fold==0,]
 checks(c(which.min(t$aic),which.min(t$bic),
          which.min(tapply(a$mae[a$fold!=0],a$r[a$fold!=0],mean)),
          which.min(tapply(a$brier[a$fold!=0],a$r[a$fold!=0],mean))),
        unlist(p[p$id==id,c("aic","bic","mae","brier")]))
}
bound=sapply(data,function(x){
 count=as.numeric(table(apply(x$y,1,paste0,collapse="")))
 sum(count*log(sum(count)/count))
})
full=u[u$fold==0 & u$r==4,]
violations=full$id[full$nll<bound[full$id]]
stopifnot(identical(as.integer(violations),c(5L,6L,12L)))
print(violations)
cat("Simulation checks passed. No models were fitted.\n")
