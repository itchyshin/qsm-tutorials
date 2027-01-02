# QSM | Methods Reference
# Open the unzipped tutorial folder in R and run this script in a fresh session.
# The website explains each step. Optional extensions are separate.
if (!file.exists("qsm-workflow.R")) stop("Open the folder containing README.txt and qsm-workflow.R, then run this script again.")
for (pkg in c("glmmTMB")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg, " first. See Before you start on the tutorial homepage.")
}

# Separate items and predictors
message("Separate items and predictors")

# Two outcome items and one recorded characteristic for three articles.
articles <- data.frame(
  article = c("i", "ii", "iii"),
  animal_food = c(1, 1, 0),
  greenhouse_gas = c(1, 0, NA),
  year = c(2018, 2019, 2020)
)
articles

# Select the response items and keep the possible predictor separately.
Y <- as.matrix(articles[c("animal_food", "greenhouse_gas")])
year <- articles$year
Y

data.frame(
  item = colnames(Y),
  observed = colSums(!is.na(Y)),
  present = colSums(Y == 1, na.rm = TRUE),
  unknown = colSums(is.na(Y))
)

# Compare two ways of handling missing values
message("Compare two ways of handling missing values")

# Work from the unzipped folder containing README.txt.
records <- read.csv("assets/restoration-practice.csv", colClasses = c(study = "character"))
items <- c("seedling_survival", "plant_cover", "species_richness", "erosion")
key <- c("Reported" = 1L, "Checked and absent" = 0L, "Unchecked" = NA_integer_)
notes <- unlist(records[items])
stopifnot(all(is.na(notes) | notes %in% names(key)))
Y <- as.matrix(as.data.frame(lapply(records[items], function(notes) unname(key[notes]))))
records$study <- trimws(records$study)
stopifnot(!anyNA(records$study), all(nzchar(records$study)), !anyDuplicated(records$study))
if (anyNA(records$year)) stop("Resolve missing years before fitting.")

complete_record <- complete.cases(Y)
table(year = records$year, complete_record = complete_record)

# For our comparison, each endpoint needs cover assessed among survival studies.
comparison_years <- c(2005, 2025)
cover_observed <- which(Y[, "seedling_survival"] == 1 & !is.na(Y[, "plant_cover"]))
cover_by_year <- table(factor(records$year[cover_observed], levels = comparison_years))
if (any(cover_by_year == 0)) stop("An endpoint has no assessed cover among survival studies.")

# Do we still have observations at both years after excluding incomplete records?
both <- cover_observed[complete_record[cover_observed]]
complete_by_year <- table(factor(records$year[both], levels = comparison_years))
if (any(complete_by_year == 0)) stop("An endpoint lacks complete records with survival reported.")

number_of_records <- nrow(Y)
item_codes <- sprintf("i%02d", seq_along(items))
long_all <- data.frame(
  value = as.vector(Y),
  item = factor(rep(item_codes, each = number_of_records), levels = item_codes),
  record = factor(rep(seq_len(number_of_records), times = length(items))),
  x = rep((records$year - 2015) / 10, times = length(items)),
  record_id = rep(records$study, times = length(items)),
  item_name = rep(items, each = number_of_records)
)
long_known <- long_all[!is.na(long_all$value), ]
long_complete <- long_all[rep(complete_record, times = length(items)), ]
long_known[long_known$record_id == "R03", c("record_id", "item_name", "value")]

library(glmmTMB)
source("qsm-workflow.R")

complete_fit <- glmmTMB(
  value ~ 0 + item + item:x + rr(0 + item | record, d = 1),
  data = long_complete, family = binomial("probit")
)
# Keep the model the same. Change only which rows it uses.
known_fit <- update(complete_fit, data = long_known)
require_usable_fit(complete_fit)
require_usable_fit(known_fit)

rbind(
  complete_records = fit_checks(complete_fit),
  known_responses = fit_checks(known_fit)
)

survival_item <- match("seedling_survival", items)
cover_item <- match("plant_cover", items)
x_years <- (comparison_years - 2015) / 10
complete_percent <- 100 * qsm_pair_contrast(complete_fit, survival_item, cover_item, x_years)
known_percent <- 100 * qsm_pair_contrast(known_fit, survival_item, cover_item, x_years)
comparison <- rbind(complete_records = complete_percent, known_cells = known_percent)
colnames(comparison) <- comparison_years
round(comparison, 1)

# Check coding choices
message("Check coding choices")

mental_health <- c(1, 1, 1, 0)
depression <- c(1, 1, 0, 0)

table(Mental_health = mental_health, Depression = depression)

# Explore the latent responses
message("Explore the latent responses")

x <- c(1.0, -0.5)
z <- c(0.6, -1.2)
beta <- c(0.3, -0.1)
loading <- c(0.8, 0.1)

eta <- -0.5 + sum(x * beta) + sum(z * loading)
round(c(linear_predictor = eta, probability = pnorm(eta)), 3)

Lambda <- rbind(
  item_1 = c(0.8, 0.1),
  item_2 = c(0.2, -0.6),
  item_3 = c(-0.4, 0.7),
  item_4 = c(0.5, 0.3)
)
Lambda %*% z

alpha <- c(-0.5, -0.2, -1.0, -0.3)
B <- rbind(c(0.3, -0.1), c(-0.2, 0.1),
           c(0.1, 0.4), c(0.0, -0.2))
alpha + B %*% x + Lambda %*% z

shared <- Lambda %*% t(Lambda)
round(shared, 2)

Psi <- diag(nrow(Lambda))
total <- shared + Psi
round(diag(shared) / diag(total), 2)

round(cov2cor(total), 2)

# Draw the loadings
message("Draw the loadings")

if (interactive()) {
  plot(Lambda, type = "n", asp = 1, xlim = c(-0.9, 1), ylim = c(-0.8, 0.95),
       xlab = "Loading on latent variable 1", ylab = "Loading on latent variable 2")
  abline(h = 0, v = 0, col = "grey80")
  arrows(0, 0, Lambda[, 1], Lambda[, 2], length = 0.1)
  text(Lambda, labels = paste("Item", 1:4), pos = c(4, 1, 3, 3))
}

turned <- Lambda
turned["item_3", ] <- -turned["item_3", ]

shared_turned <- turned %*% t(turned)
cor_turned <- cov2cor(shared_turned + Psi)

item_3_shared_variance <- shared["item_3", "item_3"]
turned_item_3_shared_variance <- shared_turned["item_3", "item_3"]
round(rbind(
  original = c(correlation = cov2cor(total)["item_1", "item_3"],
               communality = item_3_shared_variance / total["item_3", "item_3"]),
  turned = c(correlation = cor_turned["item_1", "item_3"],
             communality = turned_item_3_shared_variance / (turned_item_3_shared_variance + 1))
), 2)

# Compare probabilities
message("Compare probabilities")

set.seed(42)
n <- 10000
scores <- matrix(rnorm(2 * n), ncol = 2)
item_pair <- c("item_1", "item_3")
residual <- matrix(rnorm(2 * n), ncol = 2, dimnames = list(NULL, item_pair))

response <- scores %*% t(Lambda[item_pair, ]) + residual
response_turned <- scores %*% t(turned[item_pair, ]) + residual

proportions <- rbind(
  original = c(mean(response[, "item_1"] > 0), mean(response[, "item_3"] > 0),
               mean(response[, "item_1"] > 0 & response[, "item_3"] > 0)),
  turned = c(mean(response_turned[, "item_1"] > 0), mean(response_turned[, "item_3"] > 0),
             mean(response_turned[, "item_1"] > 0 & response_turned[, "item_3"] > 0))
)
colnames(proportions) <- c("Item 1 present", "Item 3 present", "Both present")
round(proportions, 3)

# Convert TRUE to 1 and FALSE to 0.
codes <- 1L * (response > 0)
counts <- table(item_1 = codes[, "item_1"], item_3 = codes[, "item_3"])
counts

all_records <- sum(counts)
records_with_item_1 <- sum(counts["1", ])
records_with_both <- counts["1", "1"]
round(c(
  item_1_across_records = records_with_item_1 / all_records,
  both_items_across_records = records_with_both / all_records,
  item_3_when_item_1_present = records_with_both / records_with_item_1
), 3)

item_1_probabilities <- pnorm(scores %*% Lambda["item_1", ])
item_3_probabilities <- pnorm(scores %*% Lambda["item_3", ])
both_items_probability <- mean(item_1_probabilities * item_3_probabilities)
round(c(
  both_items_across_records = both_items_probability,
  item_3_when_item_1_present = both_items_probability / mean(item_1_probabilities)
), 3)

shorter <- Lambda
shorter["item_3", ] <- shorter["item_3", ] / 2
shared_shorter <- tcrossprod(shorter)
total_shorter <- shared_shorter + Psi

round(c(
  communality = shared_shorter["item_3", "item_3"] / total_shorter["item_3", "item_3"],
  correlation = cov2cor(total_shorter)["item_1", "item_3"]
), 2)

# Fit a model to simulated data
message("Fit a model to simulated data")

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

# Each row of long contains one item's code for one record.
long <- data.frame(
  value = as.vector(Y),
  item = factor(rep(items, each = n), levels = items),
  record = factor(rep(seq_len(n), times = length(items)))
)
long[long$record == 1, ]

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

# Add 1 to each item’s variance for the part the shared pattern leaves unexplained.
shared <- as.matrix(VarCorr(fit)$cond$record)
fitted_cor <- cov2cor(shared + diag(length(items)))
generating_cor <- cov2cor(tcrossprod(loadings) + diag(length(items)))
food_item <- match("food", items)
emissions_item <- match("emissions", items)
round(c(generating = generating_cor[food_item, emissions_item],
        fitted = fitted_cor[food_item, emissions_item]), 3)

# Simulate binary responses
message("Simulate binary responses")

set.seed(123)
eta_fixed <- matrix(c(-0.5, -0.3, -0.1, 0.2, 0.3, 0.4),
                    nrow = 3, ncol = 2)
loadings <- matrix(c(0.8, 0.4), ncol = 1)
scores <- matrix(rnorm(nrow(eta_fixed)), ncol = 1)
probability <- pnorm(eta_fixed + scores %*% t(loadings))
y_simulated <- matrix(rbinom(length(probability), 1, probability),
                      nrow = nrow(probability))
y_simulated
