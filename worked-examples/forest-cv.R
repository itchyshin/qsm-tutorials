# Run after installing glmmTMB and gllvmCV. For your own map, edit this
# block before running the script. Use one row per study.
library(glmmTMB)
library(gllvmCV)
d <- read.csv(system.file("extdata", "forest-rank.csv", package="gllvmCV"))
id_col <- "study"
predictor_col <- "programme"
items <- c("survival", "cover", "richness", "biomass", "erosion", "runoff")
# For related studies, replace NULL with a column name such as "project_id".
# Give each independent study its own group ID in that column.
group_col <- NULL
divisions <- 1L

columns <- c(id_col, predictor_col, items, group_col)
stopifnot("Check the column names and use a separate column for each role." =
            !anyDuplicated(names(d)) && !anyDuplicated(columns) &&
            all(columns %in% names(d)),
          "Use at least five studies and three items for this example." =
            nrow(d) >= 5 && length(items) >= 3,
          "Use a positive whole number of divisions." =
            length(divisions) == 1 && is.finite(divisions) &&
            divisions >= 1 && divisions == floor(divisions))
ids <- trimws(as.character(d[[id_col]]))
x <- d[[predictor_col]]
stopifnot("Study IDs must be present and unique." =
            !anyNA(d[[id_col]]) && all(nzchar(ids)) && !anyDuplicated(ids),
          "Use a complete numeric predictor with at least two values." =
            is.numeric(x) && all(is.finite(x)) && length(unique(x)) > 1,
          "Each item needs observed zeros and ones. Check missing codes." =
            all(vapply(d[items], function(y)
              is.numeric(y) && setequal(y, 0:1), logical(1))))

# Divide whole groups before fitting. Each column is a new division.
if (!is.null(group_col)) {
  group <- trimws(as.character(d[[group_col]]))
  groups <- unique(group)
  stopifnot("Supply every group ID and use at least five distinct groups." =
              !anyNA(d[[group_col]]) && all(nzchar(group)) && length(groups) >= 5)
  set.seed(71)
  fold_id <- matrix(NA_integer_, nrow(d), divisions, dimnames=list(ids, NULL))
  for (j in seq_len(divisions)) {
    assignment <- sample(rep_len(1:5, length(groups)))
    fold_id[, j] <- assignment[match(group, groups)]
    for (h in 1:5) {
      train <- fold_id[, j] != h
      if (length(unique(x[train])) < 2)
        stop("A training fold has only one predictor value. Review your groups.")
    }
  }
  print(apply(fold_id, 2, table)) # studies per fold
}

# Stack item columns in order. Keep the same study ID on all its rows.
long <- data.frame(y=c(as.matrix(d[items])),
                   study=factor(rep(ids, length(items))),
                   item=factor(rep(items, each=nrow(d)), levels=items),
                   x=rep(x, length(items)))

fit <- glmmTMB(y ~ 0 + item + item:x + rr(0 + item | study, d=1),
               family=binomial("probit"), data=long)
if (is.null(group_col)) {
  forest <- cv_gllvm(fit, ranks=0:1, folds=5, repeats=divisions, seed=71, ic=TRUE)
} else {
  forest <- cv_gllvm(fit, ranks=0:1, fold_id=fold_id, seed=71, ic=FALSE)
}
# Check passed against total before comparing mae_pp and brier.
print(forest)
flagged <- subset(forest$diagnostics, !passed | retry)
if (nrow(flagged)) print(flagged)
