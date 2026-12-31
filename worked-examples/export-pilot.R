# Input to paired.py. Write one row per simulated dataset in R column order.
dir.create("food-quadrature/pilot",showWarnings=FALSE)
export_pilot <- function() {
  con <- file("food-quadrature/audit.bin","wb")
  on.exit(close(con))
  for (i in 1:1000) {
    u <- readRDS(sprintf("results/food-adjusted-bootstrap-%04d.rds",i))
    stopifnot(u$ok,length(u$b)==22,all(dim(u$S)==c(11,11)),
              length(u$generated)==227*11)
    writeBin(as.double(c(i,u$b,u$S,u$generated)),con)
  }
}
export_pilot()
