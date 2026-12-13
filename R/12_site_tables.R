# =============================================================================
# 12_site_tables.R
# Project: Where the years went (Canadian life expectancy decomposition)
# Author:  Emma Branch
#
# Purpose:
#   Small summary tables for the website, so pages load quickly instead of
#   reading the large analysis outputs.
#
#   sensitivity_by_cause.csv: contribution of each cause group to the change
#     in life expectancy (years), summed over ages, under the main analysis
#     and the two ill-defined redistribution scenarios (07), with the range.
#
# Input:  data/processed/horiuchi_sensitivity.csv
# Output: data/processed/sensitivity_by_cause.csv
#
# Run from the project root.
# =============================================================================

library(dplyr)
library(tidyr)

sens <- read.csv("data/processed/horiuchi_sensitivity.csv") %>%
  group_by(scenario, comparison, sex, cause_group) %>%
  summarise(years = sum(contribution), .groups = "drop") %>%
  mutate(scenario = recode(scenario,
    "Main (ill-defined kept)"      = "main",
    "A. Proportional"              = "proportional",
    "B. Injury-targeted, 15 to 64" = "injury_targeted")) %>%
  pivot_wider(names_from = scenario, values_from = years) %>%
  rowwise() %>%
  mutate(range_low  = min(c(main, proportional, injury_targeted)),
         range_high = max(c(main, proportional, injury_targeted))) %>%
  ungroup() %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))

write.csv(sens, "data/processed/sensitivity_by_cause.csv", row.names = FALSE)
cat("Wrote data/processed/sensitivity_by_cause.csv (", nrow(sens), "rows )\n")
