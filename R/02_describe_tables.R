# =============================================================================
# 02_describe_tables.R
# Project: Canadian life expectancy decomposition (Arriaga method)
# Author:  Emma Branch
#
# Purpose:
#   Read the raw StatCan tables saved by 01_download.R and write a plain-text
#   summary of their dimensions (years, geographies, sexes, age groups,
#   elements, and causes) to data/processed/table_dimensions.txt. This is a
#   one-off check used to plan the analysis; it does not change any data.
#
# Run from the project root.
# =============================================================================

library(dplyr)

life_tables  <- readRDS("data/raw/13100837_life_tables.rds")
deaths_cause <- readRDS("data/raw/13100392_deaths_by_cause.rds")

out_file <- "data/processed/table_dimensions.txt"
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)

# StatCan metadata columns that are not analysis categories.
skip_cols <- c("REF_DATE", "DGUID", "UOM", "UOM_ID", "SCALAR_FACTOR",
               "SCALAR_ID", "VECTOR", "COORDINATE", "STATUS", "SYMBOL",
               "TERMINATED", "DECIMALS", "GeoUID", "Date", "VALUE", "val_norm")

describe_table <- function(df, label) {
  cat("\n=====", label, "=====\n")
  cat("Rows:", nrow(df), "\n")
  cat("Years:", min(df$REF_DATE), "to", max(df$REF_DATE), "\n")
  # Category columns can be character or factor; skip hierarchy and
  # classification-code helper columns added by the cansim package.
  cat_cols <- names(df)[vapply(df, function(x) is.character(x) || is.factor(x),
                               logical(1))]
  cat_cols <- cat_cols[!cat_cols %in% skip_cols &
                       !grepl("Hierarchy|Classification Code", cat_cols)]
  for (col in cat_cols) {
    vals <- as.character(unique(df[[col]]))
    cat("\n--", col, "(", length(vals), "values ) --\n")
    cat(paste0("  ", vals), sep = "\n")
  }
  # Missing or suppressed values, by status symbol, for data-quality notes.
  if ("STATUS" %in% names(df)) {
    cat("\n-- STATUS symbols (count of rows) --\n")
    print(table(df$STATUS, useNA = "ifany"))
  }
}

sink(out_file)
describe_table(life_tables,  "13-10-0837-01 life tables")
describe_table(deaths_cause, "13-10-0392-01 deaths by grouped cause")
sink()

cat("Wrote", out_file, "\n")
