# =============================================================================
# 01_download.R
# Project: Canadian life expectancy decomposition (Arriaga method)
# Author:  Emma Branch
#
# Purpose:
#   Download the two Statistics Canada tables this project starts from, save
#   them locally, and print their dimensions (years, geographies, sexes, ages,
#   elements, and causes) so we can confirm what is available before planning
#   the analysis.
#
# Data sources (Statistics Canada Open Licence, attribution required):
#   - Table 13-10-0837-01: Life expectancy and other elements of the complete
#     life table, single-year estimates, Canada, all provinces except
#     Prince Edward Island. https://doi.org/10.25318/1310083701-eng
#   - Table 13-10-0392-01: Deaths and age-specific mortality rates, by
#     selected grouped causes (Canada only).
#     https://doi.org/10.25318/1310039201-eng
#
# Output:
#   data/raw/13100837_life_tables.rds
#   data/raw/13100392_deaths_by_cause.rds
#
# Run from the project root (the folder containing this R/ folder).
# =============================================================================

# ---- Packages ---------------------------------------------------------------
# cansim downloads StatCan tables through the Web Data Service and returns a
# tidy data frame with consistent column names.
for (pkg in c("cansim", "dplyr")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(cansim)
library(dplyr)

dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)

# ---- Download ---------------------------------------------------------------
life_tables <- get_cansim("13-10-0837-01")
deaths_cause <- get_cansim("13-10-0392-01")

# Save untouched copies, stamped with the download date in an attribute so
# the methods page can report a "data as of" date.
attr(life_tables, "downloaded") <- Sys.Date()
attr(deaths_cause, "downloaded") <- Sys.Date()
saveRDS(life_tables, "data/raw/13100837_life_tables.rds")
saveRDS(deaths_cause, "data/raw/13100392_deaths_by_cause.rds")

# ---- Describe dimensions ----------------------------------------------------
# Print every text column that has a manageable number of distinct values.
# This shows the categories without assuming exact StatCan column names.
describe_table <- function(df, label) {
  cat("\n=====", label, "=====\n")
  cat("Rows:", nrow(df), "\n")
  cat("Years:", min(df$REF_DATE), "to", max(df$REF_DATE), "\n")
  text_cols <- names(df)[vapply(df, function(x) is.character(x) || is.factor(x), logical(1))]
  skip <- c("REF_DATE", "DGUID", "UOM", "UOM_ID", "SCALAR_FACTOR",
            "SCALAR_ID", "VECTOR", "COORDINATE", "STATUS", "SYMBOL",
            "TERMINATED", "DECIMALS", "GeoUID", "Date")
  for (col in setdiff(text_cols, skip)) {
    vals <- unique(df[[col]])
    if (length(vals) <= 120 && !grepl("Hierarchy|Classification", col)) {
      cat("\n--", col, "(", length(vals), "values ) --\n")
      print(vals)
    }
  }
}

describe_table(life_tables, "13-10-0837-01 life tables")
describe_table(deaths_cause, "13-10-0392-01 deaths by grouped cause")

# Quick check against the published figure: Canada, both sexes, 2019 and
# 2024 life expectancy at birth (StatCan reported 82.22 and 82.16).
life_tables %>%
  filter(GEO == "Canada", REF_DATE %in% c("2019", "2024"),
         grepl("Life expectancy", .data[["Element"]]),
         grepl("^0 years|^0 year", .data[["Age group"]])) %>%
  select(REF_DATE, GEO, Sex, `Age group`, Element, VALUE) %>%
  print(n = 20)
