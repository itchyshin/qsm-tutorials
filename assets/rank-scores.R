# Shortcut for saved scores only. To fit models with gllvmCV, run
# source("worked-examples/forest-cv.R") from the unzipped tutorial folder.
# Run from the unzipped folder. Also allow earlier instructions that start in assets.
score_dir <- if (file.exists("assets/wash-scores.csv")) "assets" else "."
if (!file.exists(file.path(score_dir, "wash-scores.csv"))) stop("Open the unzipped tutorial folder first.")

## ---- absolute-error ----
# Work in percentages, so differences are in percentage points.
observed <- 100 * 10 / 100
predicted <- c(12, 8)
abs(predicted - observed)

## ---- read-folds ----
# Each row summarises all pairs for one fold at one rank.
wash <- read.csv(file.path(score_dir, "wash-scores.csv"))
food <- read.csv(file.path(score_dir, "food-scores.csv"))
scores <- rbind(wash, food)
keep <- c("map", "split", "fold", "rank", "n", "MAE", "Brier4")
scores <- scores[keep]
stopifnot(nrow(scores) == 500, all(xtabs(~map + split + fold + rank, scores) == 1))
first <- subset(scores, map == "wash" & split == 1 & rank == 2)
first
mean(first$MAE)

## ---- one-article ----
# The four outcomes are mutually exclusive and their probabilities sum to 1.
prob <- c(both = 0.10, food_only = 0.20, emissions_only = 0.15, neither = 0.55)
observed_pair <- c(1, 0, 0, 0)
sum((prob - observed_pair)^2)

## ---- summarise-ranks ----
# For each split, give each fold the same weight in the MAE.
# Weight fold Brier scores by group size so each record counts equally.
one_split <- function(d) {
  data.frame(map = d$map[1], split = d$split[1], rank = d$rank[1],
             MAE = mean(d$MAE), Brier = weighted.mean(d$Brier4, d$n))
}
groups <- split(scores, scores[c("map", "split", "rank")])
by_split <- do.call(rbind, lapply(groups, one_split))
by_split$lowest_MAE <- with(by_split, MAE == ave(MAE, map, split, FUN = min))
by_split$lowest_Brier <- with(by_split, Brier == ave(Brier, map, split, FUN = min))
means <- aggregate(cbind(MAE, Brier) ~ map + rank, by_split, mean)
wins <- aggregate(cbind(lowest_MAE, lowest_Brier) ~ map + rank, by_split, sum)
results <- merge(means, wins, by = c("map", "rank"))
results <- results[order(match(results$map, c("wash", "food")), results$rank), ]
rownames(results) <- NULL
stopifnot(all(results$lowest_MAE == c(0,0,9,1,0, 0,0,0,9,1)),
          all(results$lowest_Brier == c(0,0,10,0,0, 0,0,1,5,4)))
results$MAE <- round(results$MAE, 3)
results$Brier <- round(results$Brier, 5)
print(results, row.names = FALSE)

## ---- rank-recovery ----
counts <- read.csv(file.path(score_dir, "counts.csv"))
stopifnot(all(colSums(counts[1:3,-1]) == unlist(counts[4,-1])))
recovery <- with(counts, data.frame(rank, simulated = total, included = eligible,
                                    AIC = AICcorrect, BIC = BICcorrect,
                                    MAE = MAEcorrect, Brier = Briercorrect))
print(recovery, row.names = FALSE)
overall <- subset(recovery, rank == "total")
correct_pct <- round(100 * overall[c("AIC", "BIC", "MAE", "Brier")] /
                       overall$included, 1)
print(correct_pct, row.names = FALSE)

## ---- paired-choices ----
# MB counts the datasets in which MAE and Brier chose the same rank.
paired <- with(counts, data.frame(rank, different = eligible - MB,
                                  Brier_only = BrierOnlyCorrect,
                                  MAE_only = MAEOnlyCorrect,
                                  neither = NeitherCorrectWhenDifferent))
stopifnot(with(paired, all(different == Brier_only + MAE_only + neither)),
          all(counts$Briercorrect - counts$MAEcorrect ==
                paired$Brier_only - paired$MAE_only))
print(paired, row.names = FALSE)
