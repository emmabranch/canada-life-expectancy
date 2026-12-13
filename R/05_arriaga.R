# =============================================================================
# 05_arriaga.R
# Project: Canadian life expectancy decomposition (Arriaga method)
# Author:  Emma Branch
#
# Purpose:
#   Decompose differences in life expectancy at birth (e0) into contributions
#   by age group and cause of death, using the Arriaga (1984) method.
#
#   Step 1 (age): Arriaga's formula applied to StatCan's single-year complete
#     life tables (13-10-0837-01, ages 0 to 110+). The age contributions sum
#     exactly to the difference in e0.
#   Step 2 (cause): each age group's contribution is split across the 14
#     cause groups in proportion to the change in cause-specific death rates
#     (Preston, Heuveline, and Guillot 2001, section 3.5):
#       contribution(i, c) = contribution(i) * (m2[i,c] - m1[i,c]) /
#                                              (m2[i]   - m1[i])
#     Cause-specific rates are the all-cause age-specific rate from
#     13-10-0392-01 multiplied by each cause group's share of deaths.
#
#   Comparisons (Canada, by sex): 2019 to 2021, 2021 to 2024, 2019 to 2024,
#   and the female-male gap in 2019 and 2024.
#
# Inputs:  data/raw/13100837_life_tables.rds
#          data/raw/13100392_deaths_by_cause.rds
#          data/processed/deaths_by_cause_group.csv (from 03_cause_groups.R)
# Outputs: data/processed/arriaga_age_cause.csv
#          data/processed/arriaga_checks.txt
#
# Run from the project root.
# =============================================================================

library(dplyr)
library(tidyr)

# ---- Life tables: Canada, single years, normalised to a radix of 1 ---------
elements <- c(
  "Number of survivors at age x (lx)"                       = "lx",
  "Number of life years lived between age x and x+1 (Lx)"   = "Lx",
  "Cumulative number of life years lived beyond age x (Tx)" = "Tx",
  "Life expectancy (in years) at age x (ex)"                = "ex"
)

lt <- readRDS("data/raw/13100837_life_tables.rds") %>%
  filter(GEO == "Canada", as.character(Element) %in% names(elements)) %>%
  transmute(
    year    = as.integer(REF_DATE),
    sex     = as.character(Sex),
    age     = as.integer(sub(" .*", "", as.character(`Age group`))),
    element = unname(elements[as.character(Element)]),
    value   = VALUE
  ) %>%
  pivot_wider(names_from = element, values_from = value) %>%
  arrange(sex, year, age) %>%
  group_by(sex, year) %>%
  # Divide by the radix so lx, Lx, and Tx are proportions of births
  mutate(radix = first(lx), lx = lx / radix, Lx = Lx / radix,
         Tx = Tx / radix) %>%
  ungroup()

# Map single years of age to the age groups used in 13-10-0392-01
age_breaks <- c(0, 1, seq(5, 90, by = 5), Inf)
age_labels <- c("under 1 year", "1 to 4 years",
                paste(seq(5, 85, by = 5), "to", seq(9, 89, by = 5), "years"),
                "90 years and over")
lt <- lt %>%
  mutate(age_group = as.character(cut(age, age_breaks, right = FALSE,
                                      labels = age_labels)))

# ---- Arriaga by single year of age ------------------------------------------
# t1 and t2 are life tables (sorted by age, radix 1) for population 1 (the
# earlier year, or males) and population 2 (the later year, or females).
arriaga_age <- function(t1, t2) {
  stopifnot(identical(t1$age, t2$age))
  n <- nrow(t1)
  lx1 <- t1$lx; lx2 <- t2$lx
  # Direct effect: change in years lived within the age interval
  direct <- lx1 * (t2$Lx / lx2 - t1$Lx / lx1)
  # Indirect and interaction effect: more (or fewer) survivors to the next age
  # who then live the remaining years of population 2
  indirect <- c(dplyr::lead(t2$Tx)[-n] *
                  (lx1[-n] / lx2[-n] - lx1[-1] / lx2[-1]), 0)
  delta <- direct + indirect
  # Open-ended last interval (110+)
  delta[n] <- lx1[n] * (t2$Tx[n] / lx2[n] - t1$Tx[n] / lx1[n])
  tibble(age = t1$age, age_group = t1$age_group, contribution = delta)
}

# ---- Cause-specific rates by age group --------------------------------------
# All-cause age-specific death rate (per 100,000) from 13-10-0392-01
rates <- readRDS("data/raw/13100392_deaths_by_cause.rds") %>%
  filter(as.character(Characteristics) ==
           "Age-specific mortality rate per 100,000 population",
         as.character(`Cause of death (ICD-10)`) ==
           "Total, all causes of death") %>%
  transmute(year = as.integer(REF_DATE), sex = as.character(Sex),
            age_group = sub("^Age at time of death, ", "",
                            as.character(`Age at time of death`)),
            rate_all = VALUE)

cause_rates <- read.csv("data/processed/deaths_by_cause_group.csv",
                        check.names = FALSE) %>%
  filter(!age_group %in% c("all ages", "not stated")) %>%
  left_join(rates, by = c("year", "sex", "age_group")) %>%
  # Cause-specific rate = all-cause rate x cause share of deaths
  mutate(rate = ifelse(total > 0, rate_all * deaths / total, 0)) %>%
  select(year, sex, age_group, cause_group, rate, rate_all)

# ---- Run one comparison -----------------------------------------------------
decompose <- function(label, year1, sex1, year2, sex2) {
  t1 <- lt %>% filter(year == year1, sex == sex1)
  t2 <- lt %>% filter(year == year2, sex == sex2)
  by_age <- arriaga_age(t1, t2) %>%
    group_by(age_group) %>%
    summarise(age_contribution = sum(contribution), .groups = "drop")

  r1 <- cause_rates %>% filter(year == year1, sex == sex1) %>%
    select(age_group, cause_group, m1 = rate, m1_all = rate_all)
  r2 <- cause_rates %>% filter(year == year2, sex == sex2) %>%
    select(age_group, cause_group, m2 = rate, m2_all = rate_all)

  r1 %>%
    inner_join(r2, by = c("age_group", "cause_group")) %>%
    left_join(by_age, by = "age_group") %>%
    mutate(
      share = (m2 - m1) / (m2_all - m1_all),
      contribution = age_contribution * share,
      # Flag age groups where all-cause rates barely changed: the cause
      # shares are then unstable, even though they still sum to 1
      small_change = abs(m2_all - m1_all) / m1_all < 0.01,
      comparison = label,
      e0_1 = t1$ex[t1$age == 0], e0_2 = t2$ex[t2$age == 0]
    )
}

comparisons <- bind_rows(
  expand_grid(sex = c("Both sexes", "Males", "Females"),
              tibble(label = c("2019 to 2021", "2021 to 2024", "2019 to 2024"),
                     year1 = c(2019, 2021, 2019),
                     year2 = c(2021, 2024, 2024))) %>%
    mutate(sex1 = sex, sex2 = sex),
  tibble(sex = "Female minus male", label = c("Sex gap 2019", "Sex gap 2024"),
         year1 = c(2019, 2024), year2 = c(2019, 2024),
         sex1 = "Males", sex2 = "Females")
)

# Run every comparison and stack the results
results <- bind_rows(Map(
  function(label, year1, sex1, year2, sex2, sex) {
    decompose(label, year1, sex1, year2, sex2) %>% mutate(sex = sex)
  },
  comparisons$label, comparisons$year1, comparisons$sex1,
  comparisons$year2, comparisons$sex2, comparisons$sex
)) %>%
  mutate(age_group = factor(age_group, levels = age_labels)) %>%
  arrange(comparison, sex, age_group, cause_group)

write.csv(results, "data/processed/arriaga_age_cause.csv", row.names = FALSE)

# ---- Checks and summaries ---------------------------------------------------
sink("data/processed/arriaga_checks.txt")

cat("Check 1: decomposition total vs published change in e0 (years).\n",
    "Differences should be close to 0 (published ex is rounded).\n\n")
print(as.data.frame(results %>%
  group_by(comparison, sex) %>%
  summarise(e0_1 = first(e0_1), e0_2 = first(e0_2),
            published_change = round(first(e0_2) - first(e0_1), 3),
            decomposed = round(sum(contribution), 3), .groups = "drop") %>%
  mutate(difference = round(decomposed - published_change, 3))))

cat("\nCheck 2: age groups with <1% change in all-cause rate (unstable cause",
    "shares)\n\n")
print(as.data.frame(results %>% filter(small_change) %>%
  distinct(comparison, sex, age_group)))

cat("\nContribution by cause group (years of e0), Both sexes and sex gap\n\n")
print(as.data.frame(results %>%
  filter(sex %in% c("Both sexes", "Female minus male")) %>%
  group_by(comparison, cause_group) %>%
  summarise(years = round(sum(contribution), 3), .groups = "drop") %>%
  pivot_wider(names_from = comparison, values_from = years)), right = FALSE)

cat("\nContribution by age group (years of e0), Both sexes\n\n")
print(as.data.frame(results %>%
  filter(sex == "Both sexes") %>%
  group_by(comparison, age_group) %>%
  summarise(years = round(sum(contribution), 3), .groups = "drop") %>%
  pivot_wider(names_from = comparison, values_from = years)))
sink()

cat("Wrote data/processed/arriaga_age_cause.csv and arriaga_checks.txt\n")
