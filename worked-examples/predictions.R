# Compare predicted and observed co-occurrence over all pairs.
score_pairs <- function(a,u) {
  Y <- a$Y
  p <- ncol(Y)
  ij <- which(upper.tri(diag(p)),arr.ind=TRUE)
  ix <- which(ij[,1]==a$pair[1] & ij[,2]==a$pair[2])
  stopifnot(length(ix)==1)
  A <- Y[,ij[,1]]
  B <- Y[,ij[,2]]
  PA <- PB <- P <- A*NA_real_
  for (x in unique(a$x)) {
    keep <- a$x==x
    pr <- pair_prediction(u,x,ij)
    PA[keep,] <- rep(pr$A,each=sum(keep))
    PB[keep,] <- rep(pr$B,each=sum(keep))
    P[keep,] <- rep(pr$both,each=sum(keep))
  }
  # For each pair, compare the percentages coded for both items.
  err <- 100*abs(colMeans(P-A*B))
  # For each record, compare all four possible outcomes.
  predictions <- list(P,PA-P,PB-P,1-PA-PB+P)
  observed <- list(A*B,A*(1-B),(1-A)*B,(1-A)*(1-B))
  stopifnot(min(unlist(predictions)) > -1e-9, max(abs(Reduce('+',predictions)-1)) < 1e-12)
  brier <- Reduce('+',Map(function(y,p) (y-p)^2,observed,predictions))
  given_A <- ifelse(A==1,P/PA,(PB-P)/(1-PA))
  given_B <- ifelse(B==1,P/PB,(PA-P)/(1-PB))
  stopifnot(all(is.finite(c(given_A,given_B))))
  eligible <- if (a$map=="food") rep(TRUE,nrow(Y)) else A[,ix]==1
  stopifnot(any(eligible))
  data.frame(n=nrow(Y),pass=u$passed,MAE=mean(err),
             Brier11=mean((P-A*B)^2),Brier4=mean(brier),
             conditional=mean(((given_A-B)^2+(given_B-A)^2)/2),
             focal_n=sum(eligible),focal=mean((given_A[eligible,ix]-B[eligible,ix])^2),
             focal11=err[ix])
}
