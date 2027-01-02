# From the gllvmCV directory: Rscript --vanilla tests/probabilities.R
library(gllvmCV)
for (n in c(".joint_probs",".score_fold",".score_division"))
  assign(n,getFromNamespace(n,"gllvmCV"))
close_to <- function(a,b,tol=1e-8)
  stopifnot(length(a)==length(b),max(abs(a-b)) < tol)
reject <- function(x) stopifnot(inherits(try(force(x),silent=TRUE),"try-error"))
nm <- letters[1:4]
sets <- lapply(1:4,function(k)nm[seq_len(k)])
eta <- matrix(c(0,.2,.2,.3,-.3,-.2,-.2,.4),2,4,
              dimnames=list(c("R1","R2"),nm))
zero <- matrix(0,4,0,dimnames=list(nm,NULL))
Y <- matrix(c(0,1,1,1,1,0,0,1),2,4,dimnames=dimnames(eta))
for (link in c("logit","probit")) {
  inv <- if (link=="logit") plogis else pnorm
  # Rank zero: conditional independence even for four items.
  a <- .joint_probs(eta,zero,link,sets)
  close_to(a[[4]][,"1111"],apply(inv(eta),1,prod))
  close_to(a[[2]][,"01"],inv(-eta[,1])*inv(eta[,2]))
  close_to(.score_fold(a,Y)$brier[1],2*mean((inv(eta[,1])-Y[,1])^2))
  for (q in 1:4) {
    L <- matrix(.17*sin(seq_len(4*q)),4,q,dimnames=list(nm,NULL))
    p <- .joint_probs(eta,L,link,sets)
    for(k in 2:4) {
      j <- seq_len(ncol(p[[k]])/2)
      close_to(p[[k]][,j]+p[[k]][,j+length(j)],p[[k-1]])
    }
    # Permuting axes and changing a loading sign together with its axis
    # preserves shared covariance. A new item order only relabels patterns.
    tL <- L[,rev(seq_len(q)),drop=FALSE]
    tL[,1] <- -tL[,1]
    w <- .joint_probs(eta,tL,link,list(rev(nm)))[[1]]
    idx <- vapply(strsplit(colnames(w),""),function(v)paste(rev(v),collapse=""),"")
    close_to(w,p[[4]][,idx])
  }
  # Rank four, independent loadings, independent univariate references.
  L <- diag(c(.25,.3,.18,.15))
  rownames(L) <- nm
  h <- .joint_probs(eta,L,link,list(nm))[[1]]
  marg <- vapply(1:4,function(j)integrate(function(z)
    inv(eta[1,j]+L[j,j]*z)*dnorm(z),-Inf,Inf,rel.tol=1e-11)$value,0)
  close_to(h[1,"1111"],prod(marg))
  # Scores change when outcomes are flipped but predictions cannot.
  old <- .score_fold(a,Y)
  changed <- .score_fold(a,1-Y)
  stopifnot(identical(old$predicted_pct,changed$predicted_pct))
  reject(.score_fold(a,Y[2:1,]))
  reject(.score_fold(a,Y*NA_real_))
  reject(.joint_probs(eta,L[4:1,],link,sets))
  reject(.joint_probs(eta,L,link,list(nm,rev(nm))))
}
# Analytic bivariate probit orthant with nonzero shared variance.
L <- matrix(c(1,-1,0,0),4,1,dimnames=list(nm,NULL))
p <- .joint_probs(eta*0,L,"probit",sets)
close_to(p[[2]][,"11"],rep(.25+asin(-.5)/(2*pi),2))
# Equal fold weights for MAE, record weights for Brier. With a constant
# forecast of .25, fold 1 has one presence, fold 2 has two absences.
score <- function(ids,truth,sel=sets) {
  m <- matrix(qlogis(.25),length(ids),4,dimnames=list(ids,nm))
  .score_fold(.joint_probs(m,zero,"logit",sel),m*0+truth)
}
one <- score("1",1)
two <- score(c("2","3"),0)
s <- .score_division(list(one,two))
close_to(s$mae_pp[1],50)
close_to(s$brier[1],2*(.75^2+2*.25^2)/3)
reject(.score_division(list(one,one)))
reject(.score_division(list(one,score(c("2","3"),0,rev(sets)))))
reject(.score_division(list(one,NULL)))
# Unresolved integration and invalid links must not yield a score.
reject(.joint_probs(eta,zero,"cloglog",sets))
reject(.joint_probs(eta,L*1e4,"logit",list(nm[1:2])))
# Steep probit responses can exhaust the Hermite rule. At zero thresholds
# P(11) = 1/4 + asin(rho)/(2*pi), also for a negatively correlated pair.
for (sgn in c(-1,1)) {
  steep <- matrix(c(50,sgn*10),2,1,dimnames=list(nm[1:2],NULL))
  eta2 <- eta[1,1:2,drop=FALSE]*0
  p <- .joint_probs(eta2, steep, "probit",list(nm[1:2]))[[1]]
  both <- .25 + asin(sgn*500/sqrt(2501*101))/(2*pi)
  close_to(as.numeric(p), c(both,.5-both,.5-both,both),1e-10)
  # Asymmetric thresholds also check the two off-diagonal cells.
  a <- c(.6,-.4)
  z <- getFromNamespace(".probit_pair","gllvmCV")(a,steep,1e-10)
  close_to(c(sum(z[c(2,4)]),sum(z[c(3,4)])),pnorm(a/sqrt(c(2501,101))))
}
cat("PASS: analytic, numerical, order, label, failure and weighting checks\n")
