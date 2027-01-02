# QSM | Foundations
# Open the unzipped tutorial folder in R and run this script in a fresh session.
# The website explains each step. Optional extensions are separate.
if (!file.exists("qsm-workflow.R")) stop("Open the folder containing README.txt and qsm-workflow.R, then run this script again.")
for (pkg in c("glmmTMB")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg, " first. See Before you start on the tutorial homepage.")
}

# Read the restoration studies
message("Read the restoration studies")

# Work from the unzipped folder containing README.txt.
records <- read.csv("assets/restoration-practice.csv",
                    na.strings = c("", "NA"), colClasses = c(study = "character"))
id <- trimws(records[["study"]])
stopifnot("Each study needs one unique, nonblank ID" =
            length(id) == nrow(records) && !anyNA(id) &&
            all(nzchar(id)) && !anyDuplicated(id))
head(records[c("study", "seedling_survival", "plant_cover")], 6)

# Use the item column names and the exact labels in your data.
items <- c("seedling_survival", "plant_cover", "species_richness", "erosion")
key <- c("Reported" = 1L, "Checked and absent" = 0L, "Unchecked" = NA_integer_)
notes <- unlist(records[items])
stopifnot(all(is.na(notes) | notes %in% names(key)))

codes <- lapply(records[items], function(notes) unname(key[notes]))
Y <- as.matrix(as.data.frame(codes))
Y[1:6, c("seedling_survival", "plant_cover")]

# Count both codes by year
message("Count both codes by year")

years <- c(2005, 2025)
stopifnot("Choose two distinct years in order" =
            is.numeric(years) && length(years) == 2L &&
            all(is.finite(years)) && years[1] < years[2])
among_survival <- which(Y[, "seedling_survival"] == 1 & records$year %in% years)
counts <- table(
  year = factor(records$year[among_survival], levels = years),
  plant_cover = factor(Y[among_survival, "plant_cover"], levels = 0:1)
)
counts

complete <- complete.cases(Y) & !is.na(records$year)
records$study[!complete]

survival_records <- which(complete & Y[, "seedling_survival"] == 1)
support <- table(
  year = factor(records$year[complete], levels = years),
  survival = factor(Y[complete, "seedling_survival"], levels = 0:1)
)
fit_support <- data.frame(
  year = years,
  counted_among_survival = as.integer(rowSums(counts)),
  complete_with = as.integer(support[, "1"]),
  complete_without = as.integer(support[, "0"])
)
print(fit_support, row.names = FALSE)

if (any(support == 0L)) {
  stop("A survival group has no complete records in a comparison year. ",
       "Check the table and missing codes before comparing both groups.")
}

# Fit the simple regression
message("Fit the simple regression")

reference_year <- 2015
# Centre at the middle year. One step in time is ten years.
time <- (records$year - reference_year) / 10
cover_data <- data.frame(cover = Y[, "plant_cover"], time = time)
cover_fit <- glm(cover ~ time, family = binomial("probit"),
                 data = cover_data[survival_records, ])
x_years <- (years - reference_year) / 10
cover_percent <- 100 * predict(cover_fit, data.frame(time = x_years), type = "response")
data.frame(year = years, fitted_percent = round(cover_percent, 1))

round(diff(cover_percent), 1)

# Put the four outcomes into long form
message("Put the four outcomes into long form")

source("qsm-workflow.R")

stopifnot(!anyNA(records$study), !anyDuplicated(records$study))
x <- time[complete]
long <- make_long(Y[complete, ], x, records$study[complete])
head(show_record(long), 3)

# Fit and check the GLLVM
message("Fit and check the GLLVM")

library(glmmTMB)
# Give each item its own starting level and change with year.
# d = 1 gives each record one shared score that connects its four items.
map_fit <- glmmTMB(
  value ~ 0 + item + item:x + rr(0 + item | record, d = 1),
  data = long, family = binomial("probit")
)
# Stop here if the fitting calculation has not settled.
require_usable_fit(map_fit)

fit_checks(map_fit)

# Compare plant cover reporting
message("Compare plant cover reporting")

survival_item <- match("seedling_survival", items)
cover_item <- match("plant_cover", items)

cover_with_survival <- 100 * qsm_pair_contrast(
  map_fit, survival_item, cover_item, x_years
)
cover_without_survival <- 100 * vapply(x_years, function(year_value) {
  probabilities <- pair_probabilities(map_fit, survival_item, cover_item, x = year_value)
  probabilities[["second_item_when_first_absent"]]
}, numeric(1))

comparison <- data.frame(
  survival_reported = c("Yes", "No"),
  earlier = c(cover_with_survival[1], cover_without_survival[1]),
  later = c(cover_with_survival[2], cover_without_survival[2])
)
comparison$change_pp <- round(comparison$later - comparison$earlier, 1)
comparison$earlier <- round(comparison$earlier, 1)
comparison$later <- round(comparison$later, 1)
names(comparison)[2:3] <- paste0("percent_", years)
print(comparison)
