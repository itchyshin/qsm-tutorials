## ---- first-simulate ----
library(glmmTMB)

# Simulate four items that share one latent variable.
set.seed(42)
n <- 1200
items <- c("food", "emissions", "water", "cost")
loadings <- c(0.8, 0.7, -0.5, 0.6)
score <- rnorm(n)
residual <- matrix(rnorm(n * length(items)), nrow = n)
Y <- 1L * (outer(score, loadings) + residual > 0)
colnames(Y) <- items
head(Y)

## ---- first-long ----
# Each row of long contains one item's code for one record.
long <- data.frame(
  value = as.vector(Y),
  item = factor(rep(items, each = n), levels = items),
  record = factor(rep(seq_len(n), times = length(items)))
)
long[long$record == 1, ]

## ---- first-model ----
fit <- glmmTMB(value ~ 0 + item + rr(0 + item | record, d = 1),
               data = long, family = binomial("probit"),
               control = glmmTMBControl(optCtrl = list(rel.tol = 1e-12)))
checks <- data.frame(convergence = fit$fit$convergence,
            positive_hessian = fit$sdr$pdHess,
            max_gradient = max(abs(fit$obj$gr(fit$fit$par))))
print(checks)
if (!isTRUE(checks$convergence == 0 &&
            checks$positive_hessian &&
            is.finite(checks$max_gradient) &&
            checks$max_gradient <= 0.001)) {
  stop("Fit failed the numerical checks. Inspect the diagnostics before interpreting it.",
       call. = FALSE)
}

## ---- first-result ----
# Add 1 to each item’s variance for the part the shared pattern leaves unexplained.
shared <- as.matrix(VarCorr(fit)$cond$record)
fitted_cor <- cov2cor(shared + diag(length(items)))
generating_cor <- cov2cor(tcrossprod(loadings) + diag(length(items)))
food_item <- match("food", items)
emissions_item <- match("emissions", items)
round(c(generating = generating_cor[food_item, emissions_item],
        fitted = fitted_cor[food_item, emissions_item]), 3)
