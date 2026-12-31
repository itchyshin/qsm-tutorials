# From the covariance matrix, obtain a factor with q columns.
factor_loadings <- function(S,q) {
  e <- eigen(S,symmetric=TRUE)
  keep <- seq_len(q)
  stopifnot(e$values[q]>1e-8)
  L <- sweep(e$vectors[,keep,drop=FALSE],2,sqrt(e$values[keep]),"*")
  stopifnot(max(abs(tcrossprod(L)-S))<1e-6)
  L
}

# Use the same reference for every bootstrap sample of a given map.
rotate_reference <- function(a,point) {
  F <- factor_loadings(point$S,a$rank)
  L <- as.matrix(stats::varimax(F)$loadings)
  if (a$map=="food") {
    direction <- apply(L,2,function(x) sign(x[which.max(abs(x))]))
    L <- sweep(L,2,direction,"*")
  }
  stopifnot(max(abs(tcrossprod(L)-point$S))<1e-6)
  colnames(L) <- paste0("LV",seq_len(a$rank))
  rownames(L) <- colnames(a$Y)
  L
}

# Orthogonal Procrustes alignment. Include every item, even when the
# figure labels only a subset of them. Stop on an ill-defined rotation.
align_loadings <- function(S,reference) {
  F <- factor_loadings(S,ncol(reference))
  v <- svd(crossprod(F,reference))
  stopifnot(min(v$d)>max(1e-8,max(v$d)*1e-8))
  aligned <- F%*%v$u%*%t(v$v)
  stopifnot(max(abs(tcrossprod(aligned)-S))<1e-5)
  dimnames(aligned) <- dimnames(reference)
  aligned
}

# Food-policy article scores are conditional modes given the fitted parameters.
food_scores <- function(a,u,L) {
  stopifnot(a$map=="food",length(u$b)==22)
  t(vapply(seq_len(nrow(a$Y)),function(i) {
    s <- 2*as.numeric(a$Y[i,])-1
    o <- u$b[1:11]+a$x[i]*u$b[12:22]
    v <- function(x) s*drop(o+L%*%x)
    fn <- function(x) sum(x*x)/2-sum(pnorm(v(x),log.p=TRUE))
    gr <- function(x) x-drop(crossprod(L,s*exp(dnorm(v(x),log=TRUE)-pnorm(v(x),log.p=TRUE))))
    z <- optim(rep(0,3),fn,gr,method="BFGS",control=list(reltol=1e-14))
    stopifnot(z$convergence==0,max(abs(gr(z$par)))<1e-5)
    z$par
  },numeric(3)))
}

wash_scores <- function(B,L) {
  # B contains each study's contribution from the random effects for each theme.
  Z <- B%*%L%*%solve(crossprod(L))
  stopifnot(max(abs(Z%*%t(L)-B))<1e-6)
  Z
}
