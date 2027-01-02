# Start in worked-examples after running prepare-wash.R and prepare-food.R.
# This file defines the functions. Sourcing it does not launch the analysis.
library(gllvmCV)
source("models.R")
.example_dir <- getwd()

map_template <- function(map) {
  old <- setwd(.example_dir)
  on.exit(setwd(old))
  a <- read_map(map)
  n <- nrow(a$Y)
  p <- ncol(a$Y)
  d <- data.frame(value=c(a$Y), x=rep(a$x,p),
                  unit=factor(rep(seq_len(n),p)),
                  trait=factor(rep(seq_len(p),each=n)))
  priors <- data.frame(prior="normal(0,0.75)",class="ranef",coef="unit")
  if (map=="wash") {
    X <- model.matrix(~0+trait+trait:x,d)
    priors <- rbind(data.frame(prior="normal(0,10)",class="fixef",
                               coef=colnames(X)),priors)
  }
  # The template supplies the data, formula and penalties. cv_gllvm()
  # estimates the parameters again using only each training sample.
  glmmTMB(value~0+trait+trait:x+rr(0+trait|unit,d=1),family=binomial("probit"),
          data=d,priors=priors)
}

map_folds <- function(n, divisions=1:10) {
  stopifnot(length(divisions)>0,all(divisions %in% 1:10),!anyDuplicated(divisions))
  groups <- vapply(divisions,function(i) {
    set.seed(987+i)
    sample(rep(1:5,length.out=n))
  },integer(n))
  rownames(groups) <- as.character(seq_len(n))
  groups
}

check_map <- function(map, divisions=1:10, ranks=0:4) {
  old <- setwd(.example_dir)
  on.exit(setwd(old))
  model <- map_template(map)
  groups <- map_folds(nrow(read_map(map)$Y), divisions)
  result <- cv_gllvm(model, ranks=ranks, fold_id=groups, qsm_starts=TRUE)
  result$division_ids <- divisions
  result$item_names <- colnames(read_map(map)$Y)
  result
}

# Example (the full comparison takes time):
# wash <- check_map("wash")
# food <- check_map("food")
# print(wash)
# print(food)
# subset(wash$diagnostics, !passed | retry)
