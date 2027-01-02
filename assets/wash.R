# QSM | Wash
# Open the unzipped tutorial folder in R and run this script in a fresh session.
# The website explains each step. Optional extensions are separate.
if (!file.exists("qsm-workflow.R")) stop("Open the folder containing README.txt and qsm-workflow.R, then run this script again.")
for (pkg in c("glmmTMB", "readxl")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg, " first. See Before you start on the tutorial homepage.")
}

# Read the WASH workbook
message("Read the WASH workbook")

library(readxl)
raw <- read_excel("worked-examples/original/wash-original-supplement-S6.xlsx",
                  sheet = "Evidence database", skip = 4,
                  .name_repair = "minimal")
row_type <- raw[["Part of a broader study?"]]
table(row_type)

link_id <- raw[["Study link ID"]]
rows <- which(link_id == "51709554")
outcomes <- strsplit(raw[["Outcomes"]][rows], "|", fixed = TRUE)
has_theme <- function(theme) {
  vapply(outcomes, function(z) theme %in% trimws(z), logical(1))
}
linked <- data.frame(
  row = ifelse(row_type[rows] == "Yes", "Paper", "Summary"),
  inclusion = raw[["Intervention with GESI component"]][rows],
  service = has_theme("Service quality"),
  equality = has_theme("(Non)discrimination & equality")
)
print(linked, row.names = FALSE)

# Keep one record per study
message("Keep one record per study")

single <- which(row_type == "No")
summary_rows <- which(row_type == "Summary line for linked publications")
summary_rows <- summary_rows[order(link_id[summary_rows])]
studies <- raw[c(single, summary_rows), ]
nrow(studies)

outcome_text <- studies[["Outcomes"]]
stopifnot(!anyNA(outcome_text), all(nzchar(trimws(outcome_text))))
labels <- lapply(strsplit(outcome_text, "|", fixed = TRUE), trimws)
as.integer("Knowledge of WASH" %in% labels[[1]])

themes <- sort(unique(unlist(labels)))
all_themes <- sapply(themes, function(theme) {
  lengths(lapply(labels, intersect, y = theme))
})
Y <- all_themes[, colSums(all_themes) >= 10, drop = FALSE]

inclusion <- studies[["Intervention with GESI component"]]
stopifnot(all(inclusion %in% c("Yes", "No")))
x <- as.integer(inclusion == "Yes")
dim(Y)

table(x)
c(single = sum(x[seq_along(single)]),
  linked = sum(x[-seq_along(single)]),
  total = sum(x))

# Check the response matrix
message("Check the response matrix")

source("qsm-workflow.R")

study_id <- sprintf("study_%03d", seq_len(nrow(Y)))
wash <- list(Y = Y, x = x, ids = study_id, name = colnames(Y))
dim(wash$Y)

wash_preview <- data.frame(
  study = wash$ids, inclusion = wash$x,
  wash$Y[, 1:3], check.names = FALSE
)
head(wash_preview, 5)

# Count both outcomes
message("Count both outcomes")

wash_knowledge_item <- match("Knowledge of WASH", wash$name)
service_quality_item <- match("Service quality", wash$name)

has_knowledge <- wash$Y[, wash_knowledge_item] == 1
table(inclusion = wash$x[has_knowledge],
      service_quality = wash$Y[has_knowledge, service_quality_item])

sort(colSums(wash$Y))

table(themes_per_study = rowSums(wash$Y))

table(knowledge = wash$Y[, wash_knowledge_item], service_quality = wash$Y[, service_quality_item])

table(inclusion = wash$x)

# Reshape and fit without the inclusion indicator
message("Reshape and fit without the inclusion indicator")

fit_route <- "fresh"
long <- make_long(wash$Y, wash$x, wash$ids)
head(show_record(long), 3)

stopifnot(identical(fit_route, "fresh"))
library(glmmTMB)

free_priors <- make_priors(long, fixed_sd = 10, loading_sd = 0.75,
                           predictor = FALSE)
# There is one intercept per theme and d = 2 shared patterns across studies.
wash_free_glmm_fresh <- glmmTMB(
  value ~ 0 + item + rr(0 + item | record, d = 2),
  data = long, family = binomial("probit"), priors = free_priors,
  # Use the worked example’s tighter stopping tolerance.
  control = glmmTMBControl(optCtrl = list(rel.tol = 1e-12))
)
checks <- fit_checks(wash_free_glmm_fresh)
print(checks)
stopifnot("Fresh fit did not pass the numerical checks" =
            checks$code == 0 && checks$positive_hessian &&
            is.finite(checks$max_gradient) && checks$max_gradient <= 0.001)
wash_free_glmm <- wash_free_glmm_fresh

free_r <- latent_cor_glmmtmb(wash_free_glmm)
round(free_r[wash_knowledge_item, service_quality_item], 3)

probabilities <- pair_probabilities(wash_free_glmm, wash_knowledge_item, service_quality_item, predictor = FALSE)
label_pair_probabilities(probabilities, "WASH knowledge", "service quality")

# Fit with the inclusion indicator
message("Fit with the inclusion indicator")

stopifnot(identical(fit_route, "fresh"))
library(glmmTMB)

wash_priors <- make_priors(long, fixed_sd = 10, loading_sd = 0.75)
# Allow the difference between the two groups to vary by item.
wash_incl_glmm_fresh <- glmmTMB(
  value ~ 0 + item + item:x + rr(0 + item | record, d = 2),
  data = long, family = binomial("probit"), priors = wash_priors
)
checks <- fit_checks(wash_incl_glmm_fresh)
print(checks)
stopifnot("Fresh fit did not pass the numerical checks" =
            checks$code == 0 && checks$positive_hessian &&
            is.finite(checks$max_gradient) && checks$max_gradient <= 0.001)
wash_incl_glmm <- wash_incl_glmm_fresh

wash_r <- latent_cor_glmmtmb(wash_incl_glmm)
round(wash_r[wash_knowledge_item, service_quality_item], 3)

# Compare the two groups
message("Compare the two groups")

none_recorded <- pair_probabilities(wash_incl_glmm, wash_knowledge_item, service_quality_item, x = 0)
inclusion_recorded <- pair_probabilities(wash_incl_glmm, wash_knowledge_item, service_quality_item, x = 1)
comparison <- label_pair_probabilities(none_recorded, "WASH knowledge", "service quality")
names(comparison)[2] <- "No recorded inclusion (%)"
comparison[["Recorded inclusion (%)"]] <- round(100 * inclusion_recorded, 1)
print(comparison)
