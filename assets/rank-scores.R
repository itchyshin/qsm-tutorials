## ---- absolute-error ----
# Work in percentages, so differences are in percentage points.
observed <- 10
predicted <- c(12, 8)
abs(predicted - observed)

## ---- read-folds ----
# Each row summarises all pairs for one fold at one rank.
wash <- read.csv("wash-scores.csv")
food <- read.csv("food-scores.csv")
scores <- rbind(wash, food)
keep <- c("map", "split", "fold", "rank", "n", "MAE", "Brier4")
scores <- scores[keep]
stopifnot(nrow(scores) == 500, all(xtabs(~map + split + fold + rank, scores) == 1))
first <- subset(scores, map == "wash" & split == 1 & rank == 2)
first
mean(first$MAE)

## ---- summarise-ranks ----
# For each split, give each fold the same weight in the MAE.
# Weight fold Brier scores by group size so each record counts equally.
one_split <- function(d) {
  data.frame(map = d$map[1], split = d$split[1], rank = d$rank[1],
             MAE = mean(d$MAE), Brier = weighted.mean(d$Brier4, d$n))
}
groups <- split(scores, scores[c("map", "split", "rank")])
by_split <- do.call(rbind, lapply(groups, one_split))
by_split$lowest <- with(by_split, MAE == ave(MAE, map, split, FUN = min))
means <- aggregate(cbind(MAE, Brier) ~ map + rank, by_split, mean)
wins <- aggregate(lowest ~ map + rank, by_split, sum)
results <- merge(means, wins, by = c("map", "rank"))
results <- results[order(match(results$map, c("wash", "food")), results$rank), ]
rownames(results) <- NULL
stopifnot(all(results$lowest == c(0,0,9,1,0, 0,0,0,9,1)))
results$MAE <- round(results$MAE, 3)
results$Brier <- round(results$Brier, 5)
print(results, row.names = FALSE)

## ---- rank-recovery ----
recovery <- read.csv("counts.csv", check.names = FALSE)
names(recovery)[1] <- "rank"
recovery <- recovery[c("rank","eligible","AICcorrect","BICcorrect",
                       "MAEcorrect","Briercorrect","same","allright")]
names(recovery) <- c("rank","eligible","AIC","BIC","MAE","Brier",
                     "agreed","agreed_and_correct")
stopifnot(all(colSums(recovery[1:3,-1]) == unlist(recovery[4,-1])))
print(recovery, row.names = FALSE)
