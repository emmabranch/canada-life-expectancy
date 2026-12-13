# =============================================================================
# 11_export_rates.R
# Project: Where the years went (Canadian life expectancy decomposition)
# Author:  Emma Branch
#
# Purpose:
#   Export age- and cause-specific death rates for 2019 and 2024, by sex, for
#   the site's "What if?" calculator. The browser rebuilds an abridged life
#   table from these rates (same method as 06_horiuchi.R and
#   10_epi_measures.R), so readers can raise or lower several causes at once.
#
#   Rates are deaths / population at risk, where the population is implied by
#   StatCan's all-cause age-specific rate (13-10-0392-01).
#
# Inputs:  data/raw/13100392_deaths_by_cause.rds
#          data/processed/deaths_by_cause_group.csv
# Output:  data/processed/rates_for_calculator.csv
#
# Run from the project root.
# =============================================================================

library(dplyr)

age_labels <- c("under 1 year", "1 to 4 years",
                paste(seq(5, 85, by = 5), "to", seq(9, 89, by = 5), "years"),
                "90 years and over")

rates_all <- readRDS("data/raw/13100392_deaths_by_cause.rds") %>%
  filter(as.character(Characteristics) ==
           "Age-specific mortality rate per 100,000 population",
         as.character(`Cause of death (ICD-10)`) ==
           "Total, all causes of death") %>%
  transmute(year = as.integer(REF_DATE), sex = as.character(Sex),
            age_group = sub("^Age at time of death, ", "",
                            as.character(`Age at time of death`)),
            rate_all = VALUE / 1e5)

out <- read.csv("data/processed/deaths_by_cause_group.csv",
                check.names = FALSE) %>%
  filter(year %in% c(2019, 2024), age_group %in% age_labels) %>%
  left_join(rates_all, by = c("year", "sex", "age_group")) %>%
  mutate(pop = total / rate_all,
         m = signif(deaths / pop, 6),
         age_index = match(age_group, age_labels)) %>%
  select(year, sex, age_index, age_group, cause_group, m) %>%
  arrange(year, sex, cause_group, age_index)

stopifnot(!anyNA(out$m), nrow(out) == 2 * 3 * 20 * 14)
write.csv(out, "data/processed/rates_for_calculator.csv", row.names = FALSE)
cat("Wrote data/processed/rates_for_calculator.csv (", nrow(out), "rows )\n")
