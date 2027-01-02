# A small practice map. Run after installing glmmTMB and gllvmCV.
library(glmmTMB)
library(gllvmCV)
d <- read.csv(system.file("extdata", "forest-rank.csv", package="gllvmCV"))
items <- c("survival", "cover", "richness", "biomass", "erosion", "runoff")
stopifnot(!anyNA(d$study), !anyDuplicated(d$study),
          is.numeric(d$programme), all(is.finite(d$programme)),
          all(vapply(d[items], is.numeric, logical(1))),
          all(as.matrix(d[items]) %in% 0:1))

# Stack item columns in order. Keep the same study ID on all its rows.
long <- data.frame(y=c(as.matrix(d[items])),
                   study=factor(rep(d$study, length(items))),
                   item=factor(rep(items, each=nrow(d)), levels=items),
                   programme=rep(d$programme, length(items)))

fit <- glmmTMB(y ~ 0 + item + item:programme + rr(0 + item | study, d=1),
               family=binomial("probit"), data=long)
forest <- cv_gllvm(fit, ranks=0:1, folds=5, seed=71, ic=TRUE)
# Check passed against total before comparing mae_pp and brier.
print(forest)
subset(forest$diagnostics, !passed | retry)
