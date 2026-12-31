ids=as.vector(outer(1000L*1:3,1:100,'+'))
stopifnot(length(unique(ids))==300, all(table(ids%/%1000)==100))
make=function(id){
 stopifnot(id %in% ids); q=id%/%1000; j=id%%1000
 seed=7310000L+id
 set.seed(seed)
 n=2000L;p=20L
 ax=rep_len(seq_len(q),p)
 L=.8*diag(q)[ax,,drop=FALSE]
 target=rep(rep(c(.30,.40,.50,.60,.70),each=2),2)
 b=qnorm(target)*sqrt(1.64)
 Y=1L*(sweep(matrix(rnorm(n*q),n)%*%t(L)+matrix(rnorm(n*p),n),2,b,'+')>0)
 set.seed(7410000L+id);fold=sample(rep(1:5,each=n/5))
 stopifnot(all(dim(Y)==c(n,p)),all(table(fold)==400),qr(L)$rank==q)
 list(Y=Y,L=L,fold=fold,target=target)
}
grid=expand.grid(r=0:4,h=0:5)
p=20L;n=2000L
if(file.exists('id.txt'))list2env(make(scan('id.txt',quiet=TRUE)),environment())
