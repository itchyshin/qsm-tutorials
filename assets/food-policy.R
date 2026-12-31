# QSM | Food Policy
# Open the unzipped tutorial folder in R and run this script in a fresh session.
# The website explains each step. Optional extensions are separate.
if (!file.exists("qsm-workflow.R")) stop("Open the folder containing README.txt and qsm-workflow.R, then run this script again.")
for (pkg in c("glmmTMB", "readxl")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg, " first. See Before you start on the tutorial homepage.")
}

# Read the food-policy workbook
message("Read the food-policy workbook")

library(readxl)

raw <- read_excel("worked-examples/original/ran-2024-map.xlsx", sheet = "5.Database",
                  .name_repair = "minimal")
outcome_text <- raw[["Outcomes measured including proxies"]]
article_id <- as.character(raw$Item)
example_id <- "Panzone (2011) (ID:69096767)"
rows <- article_id == example_id
sum(rows)

first_list <- strsplit(outcome_text[which(rows)[1]], "\n")[[1]]
cat(strwrap(trimws(head(first_list, 2)), width = 64), sep = "\n")

# Code outcomes
message("Code outcomes")

items <- c('Changed consumption of animal sourced foods','Changed consumption of plant-based foods',
 'Greenhouse gas emissions','Willingness to pay for organic products/products with less use of pesticides',
 'Changed consumption of organic products/products with less pesticide use',
 'Change consumption of climate certified products/products with less Greenhouse gas emissions',
 'Changed consumption of products of local origin','Willingness to pay for products of local origin',
 'Willingness to pay for climate certified products/products with less Greenhouse gas emissions',
 'Willingness to pay for animal sourced foods','Water use')

stopifnot(!anyNA(outcome_text), all(nzchar(trimws(outcome_text))))
outcome_lists <- strsplit(gsub("\r", "", outcome_text), "\n", fixed = TRUE)

outcome_lists <- lapply(outcome_lists, trimws)
as.integer(items[1] %in% outcome_lists[[which(rows)[1]]])

intervention_Y <- sapply(items, function(item) {
  lengths(lapply(outcome_lists, intersect, y = item))
})
intervention_Y[rows, 1:3]

# Combine interventions into articles
message("Combine interventions into articles")

Y <- 1L * (rowsum(intervention_Y, article_id, reorder = FALSE) > 0)
dim(Y)

Y[example_id, 1:3]

year <- raw$Year[match(rownames(Y), article_id)]
stopifnot(!anyNA(year), all(raw$Year == year[match(article_id, rownames(Y))]))
x <- (year - 2018) / 10

# Check the response matrix
message("Check the response matrix")

source("qsm-workflow.R")

food <- list(Y = Y, x = x, ids = rownames(Y), name = colnames(Y))
dim(food$Y)

food_preview <- data.frame(
  article = rownames(food$Y),
  year = 2018 + 10 * food$x,
  animal_food = food$Y[, 1],
  plant_food = food$Y[, 2],
  greenhouse_gas = food$Y[, 3]
)
head(food_preview, 5)

# Count the two outcomes
message("Count the two outcomes")

food_item <- match("Changed consumption of animal sourced foods", food$name)
emissions_item <- match("Greenhouse gas emissions", food$name)

in_2018 <- food$x == 0
table(animal_food = food$Y[in_2018, food_item],
      greenhouse_gas = food$Y[in_2018, emissions_item])

sort(colSums(food$Y))

table(codes_per_article = rowSums(food$Y))

table(animal_food = food$Y[, food_item], greenhouse_gas = food$Y[, emissions_item])

table(year = food_preview$year)

# Prepare the article records
message("Prepare the article records")

fit_route <- "fresh"
long <- make_long(food$Y, food$x, food$ids)
head(show_record(long), 3)

# Fit without year (12 starts)
message("Fit without year (12 starts)")

source("assets/food-rank3.R")
food_free <- food_rank3(food, year = FALSE, route = fit_route)
food_free[c("passed", "selected", "gradient")]

round(food_free$correlation[food_item, emissions_item], 3)

round(food_pair(food_free, food_item, emissions_item), 1)

# Fit with year (12 starts)
message("Fit with year (12 starts)")

food_year <- food_rank3(food, year = TRUE, route = fit_route)
food_year[c("passed", "selected", "gradient")]

round(food_year$correlation[food_item, emissions_item], 3)

round(food_year$communality[c(food_item, emissions_item)], 2)

# Compare emissions coding across years
message("Compare emissions coding across years")

years <- 2015:2020
by_year <- t(vapply(years, function(yr)
  food_pair(food_year, food_item, emissions_item, year = yr), numeric(5)))
rownames(by_year) <- years
print(round(by_year, 1))

gap <- by_year[, "with"] - by_year[, "without"]
print(round(gap, 1))

slope <- food_year$beta[11 + emissions_item]
eta <- food_year$beta[emissions_item] + slope * (years - 2018) / 10
all_articles <- 100 * pnorm(eta / food_year$scale[emissions_item])
stopifnot(max(abs(all_articles - by_year[, "emissions"])) < 1e-8)
round(all_articles, 1)
