r=do.call(rbind,lapply(list.files('pilot',full.names=T,pattern='csv$'),read.csv))
d=read.csv('estimates.csv')
stopifnot(length(unique(r$id))==64,nrow(r)==384,all(table(r$id,r$k)==2))
pick=function(k){
 x=r[r$k==k&r$grad<=1e-4,]
 x=x[order(x$id,x$obj),]
 x[!duplicated(x$id),]
}
a=pick(1);b=pick(9)
cat('qualified',nrow(a),nrow(b),'\n')
stopifnot(all(a$k==1),all(b$k==9))
id=intersect(a$id,b$id)
a=a[match(id,a$id),];b=b[match(id,b$id),]
tt=d$term
base=d$SD0.75_k1
mat=function(t)sweep(as.matrix(t[,tt]),2,base)
A=mat(a);B=mat(b)
for(k in list(1:11,12:66)){
 for(z in list(A,B)){
 print(c(meanabsbias=mean(abs(colMeans(z[,k]))),RMSE=sqrt(mean(z[,k]^2)),MAE=mean(abs(z[,k]))))
 }
 delta=rowMeans(abs(B[,k]))-rowMeans(abs(A[,k]))
 print(c(delta=mean(delta),mcse=sd(delta)/sqrt(length(id)),improved=sum(delta<0)))
}
s=data.frame(term=tt,generating=base,laplace=d$SD0.75_k1,aghq=d$SD0.75_k13,laplace_bias=colMeans(A),aghq_bias=colMeans(B),laplace_RMSE=sqrt(colMeans(A^2)),aghq_RMSE=sqrt(colMeans(B^2)),delta_mcse=apply(B-A,2,sd)/sqrt(length(id)))
write.csv(s,'pilot-comparison.csv',row.names=F)
print(s[c('rho_1_3','rho_3_7','rho_3_11','h2_1','h2_3','h2_11','gap_2018'),],digits=4)
for(k in list(1:11,12:66)){
 e=abs(s$laplace[k]-s$aghq[k]);print(c(mean=mean(e),max=max(e),over10=sum(e>.1)))
}
print(table(r$k,r$grad>1e-4))
