source("models.R")
source("predictions.R")
args <- commandArgs(TRUE)
if (!length(args)) stop("Supply wash or food, followed by the number of repetitions (1 to 10).")
a <- read_map(args[1])
reps <- if (length(args)>1) as.integer(args[2]) else 1L
stopifnot(reps %in% 1:10)
dir.create("results",showWarnings=FALSE)
subset_map <- function(a,keep) {
  a$Y <- a$Y[keep,,drop=FALSE]
  a$x <- a$x[keep]
  a
}
rows <- list()
for (i in seq_len(reps)) {
  # All ranks use the same five groups in a given repetition.
  set.seed(987+i)
  group <- sample(rep(1:5,length.out=nrow(a$Y)))
  for (h in 1:5) {
    train <- subset_map(a, group!=h)
    test <- subset_map(a, group==h)
    for (q in 0:4) {
      message(a$map," repetition ",i,", fold ",h,", rank ",q)
      u <- fit_map(train,q=q,cv=TRUE)
      saveRDS(u,sprintf("results/%s-cv-%d-%d-%d.rds",a$map,i,h,q))
      rows[[length(rows)+1]] <- data.frame(map=a$map,split=i,fold=h,rank=q,score_pairs(test,u))
    }
  }
}
d <- do.call(rbind,rows)
stopifnot(nrow(d)==25*reps,all(xtabs(~split+fold+rank,d)==1))
write.csv(d,paste0("results/",a$map,"-scores.csv"),row.names=FALSE)
# Give each fold equal weight for MAE and each record equal weight for Brier.
r <- do.call(rbind,lapply(split(d,d[c("split","rank")]),function(z)
  data.frame(split=z$split[1],rank=z$rank[1],MAE=mean(z$MAE),
             Brier=weighted.mean(z$Brier4,z$n),focal=weighted.mean(z$focal,z$focal_n))))
r$lowest <- with(r,MAE==ave(MAE,split,FUN=min))
print(aggregate(cbind(MAE,Brier,focal)~rank,r,mean))
print(aggregate(lowest~rank,r,sum))
