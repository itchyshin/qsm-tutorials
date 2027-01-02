# From the tutorial root, run Rscript --vanilla tests/map-inputs.R
source("qsm-workflow.R")
for (p in c(4, 11, 21, 99, 100, 101)) {
  Y <- outer(1:27, seq_len(p), function(i,j) as.integer((i+j) %% 5 < 2))
  colnames(Y) <- paste0("outcome ", seq_len(p))
  x <- rep(0, nrow(Y))
  d <- make_long(Y, x)
  by_item <- split(d, d$item)
  stopifnot(length(by_item)==p)
  for (i in seq_len(p)) {
    stopifnot(all(by_item[[i]]$item_name == colnames(Y)[i]),
              identical(by_item[[i]]$value, Y[,i]))
  }
  k <- min(11,p)
  stopifnot(sum(by_item[[1]]$value * by_item[[k]]$value)==sum(Y[,1]==1 & Y[,k]==1))
}
for (bad in list(NA, "", "  ", "2")) {
  ids <- as.character(seq_len(nrow(Y)))
  ids[1] <- bad
  stopifnot(inherits(try(make_long(Y, x, ids), silent=TRUE), "try-error"))
}
