# =============================================================================
# 04_check_other_causes.R
# Project: Canadian life expectancy decomposition (Arriaga method)
# Author:  Emma Branch
#
# Purpose:
#   "All other causes" grew 34% between 2019 and 2024, much faster than the
#   named groups, while suicide deaths fell. This script breaks the remainder
#   group into its StatCan top-level causes to see what grew, and checks
#   ill-defined causes and events of undetermined intent, which can be
#   inflated in preliminary data while coroner investigations are open.
#   The result informs whether 2024 or 2023 is the endpoint year.
#
# Input:  data/raw/13100392_deaths_by_cause.rds
# Output: data/processed/other_causes_check.txt
#
# Run from the project root.
# =============================================================================

library(dplyr)
library(tidyr)

raw <- readRDS("data/raw/13100392_deaths_by_cause.rds")

deaths <- raw %>%
  transmute(
    year      = as.integer(REF_DATE),
    sex       = as.character(Sex),
    age_group = sub("^Age at time of death, ", "",
                    as.character(`Age at time of death`)),
    measure   = as.character(Characteristics),
    cause     = coalesce(as.character(`Cause of death (ICD-10)`),
                         "Blank label (probably HIV disease, verify)"),
    hierarchy = as.character(`Hierarchy for Cause of death (ICD-10)`),
    value     = VALUE
  ) %>%
  filter(sex == "Both sexes", age_group == "all ages",
         year %in% c(2019, 2021:2024))

# Top-level causes (direct children of the total) that are NOT part of a
# named cause group in 03_cause_groups.R. Together these make up
# "All other causes".
total_code <- deaths %>% filter(cause == "Total, all causes of death") %>%
  pull(hierarchy) %>% unique()
named_parents <- c(
  "Malignant neoplasms", "Diabetes mellitus", "Dementia",
  "Alzheimer's disease", "Major cardiovascular diseases", "COVID-19",
  "Influenza and pneumonia", "Other acute lower respiratory infections",
  "Chronic lower respiratory diseases", "Accidents (unintentional injuries)",
  "Intentional self-harm (suicide)"
)
other_parts <- deaths %>%
  filter(grepl(paste0("^", total_code, "\\.[0-9]+$"), hierarchy),
         !cause %in% named_parents)

# Wide table of counts, sorted by absolute change 2019 to 2024
count_table <- other_parts %>%
  filter(measure == "Number of deaths") %>%
  select(cause, year, value) %>%
  pivot_wider(names_from = year, values_from = value) %>%
  mutate(change_2019_2024 = `2024` - `2019`,
         pct_change = round(100 * change_2019_2024 / `2019`, 1)) %>%
  arrange(desc(abs(change_2019_2024)))

# Subcauses of the two categories most affected by pending investigations
watch <- deaths %>%
  filter(measure == "Number of deaths",
         grepl("undetermined intent|Symptoms, signs", cause)) %>%
  select(cause, year, value) %>%
  pivot_wider(names_from = year, values_from = value)

sink("data/processed/other_causes_check.txt")
cat("Canada, both sexes, all ages. Deaths in each top-level cause that makes",
    "up 'All other causes', sorted by absolute change 2019 to 2024.\n\n")
print(as.data.frame(count_table), right = FALSE)
cat("\nSum of these causes by year (should match 'All other causes'):\n")
print(colSums(count_table[, c("2019", "2021", "2022", "2023", "2024")],
              na.rm = TRUE))
cat("\nIll-defined causes and events of undetermined intent, with subcauses:\n\n")
print(as.data.frame(watch), right = FALSE)
sink()

cat("Wrote data/processed/other_causes_check.txt\n")
