# =============================================================================
# 06_horiuchi.R
# Project: Canadian life expectancy decomposition
# Author:  Emma Branch
#
# Purpose:
#   Decompose differences in life expectancy at birth (e0) by age group and
#   cause of death using Horiuchi, Wilmoth, and Pletcher's (2008) continuous
#   (line-integral) decomposition, via the DemoDecomp package.
#
#   Why: the Arriaga cause split (05_arriaga.R) divides by the change in the
#   all-cause death rate in each age group. When that change is near zero,
#   as for 2019 to 2024, cause contributions become unstable. Horiuchi's
#   method integrates along a path between the two sets of cause-specific
#   rates and never divides by the change, so it stays stable. Arriaga is
#   kept for the age-only decomposition and as a sensitivity analysis.
#   (Decision 11 Dec 2026.)
#
#   e0 is computed from an abridged life table (ages 0, 1 to 4, 5-year
#   groups, 90+) built from the age- and cause-specific rates in
#   13-10-0392-01. a0 uses Coale-Demeny coefficients (Preston, Heuveline,
#   and Guillot 2001, table 3.3); other ax are interval midpoints, and the
#   open interval uses L = l / m.
#
# Inputs:  data/raw/13100392_deaths_by_cause.rds
#          data/processed/deaths_by_cause_group.csv
#          data/processed/arriaga_age_cause.csv (for the comparison check)
# Outputs: data/processed/horiuchi_age_cause.csv
#          data/processed/horiuchi_checks.txt
#
# Run from the project root.
# =============================================================================

# Install missing packages into the personal R library (not into another
# project's renv library), from the main CRAN mirror.
user_lib <- path.expand(Sys.getenv("R_LIBS_USER",
                                  "~/Library/R/library"))
if (user_lib == "") user_lib <- path.expand("~/Library/R/library")
dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(user_lib, .libPaths()))
for (pkg in c("DemoDecomp", "dplyr", "tidyr")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, lib = user_lib, repos = "https://cloud.r-project.org")
  }
}
library(DemoDecomp)
library(dplyr)
library(tidyr)

age_labels <- c("under 1 year", "1 to 4 years",
                paste(seq(5, 85, by = 5), "to", seq(9, 89, by = 5), "years"),
                "90 years and over")
n_width <- c(1, 4, rep(5, 17), NA)   # interval widths; NA = open interval

# ---- Cause-specific rates by age group (per person-year) -------------------
rates_all <- readRDS("data/raw/13100392_deaths_by_cause.rds") %>%
  filter(as.character(Characteristics) ==
           "Age-specific mortality rate per 100,000 population",
         as.character(`Cause of death (ICD-10)`) ==
           "Total, all causes of death") %>%
  transmute(year = as.integer(REF_DATE), sex = as.character(Sex),
            age_group = sub("^Age at time of death, ", "",
                            as.character(`Age at time of death`)),
            rate_all = VALUE / 1e5)

cause_rates <- read.csv("data/processed/deaths_by_cause_group.csv",
                        check.names = FALSE) %>%
  filter(age_group %in% age_labels) %>%
  left_join(rates_all, by = c("year", "sex", "age_group")) %>%
  mutate(rate = ifelse(total > 0, rate_all * deaths / total, 0))

causes <- sort(unique(cause_rates$cause_group))

# Matrix of rates: rows = age groups (in order), columns = cause groups
rate_matrix <- function(yr, sx) {
  cause_rates %>%
    filter(year == yr, sex == sx) %>%
    select(age_group, cause_group, rate) %>%
    pivot_wider(names_from = cause_group, values_from = rate) %>%
    mutate(age_group = factor(age_group, levels = age_labels)) %>%
    arrange(age_group) %>%
    select(all_of(causes)) %>%
    as.matrix()
}

# ---- Life expectancy at birth from an abridged life table ------------------
e0_from_rates <- function(m, sex) {
  a0 <- function(m0) {
    if (sex == "Males")   return(0.045 + 2.684 * m0)
    if (sex == "Females") return(0.053 + 2.800 * m0)
    mean(c(0.045 + 2.684 * m0, 0.053 + 2.800 * m0))  # both sexes
  }
  k  <- length(m)
  ax <- c(a0(m[1]), 1.5, rep(2.5, 17), NA)
  qx <- n_width * m / (1 + (n_width - ax) * m)
  qx[k] <- 1
  lx <- cumprod(c(1, 1 - qx[-k]))
  dx <- lx * qx
  Lx <- n_width * lx - (n_width - ax) * dx
  Lx[k] <- lx[k] / m[k]
  sum(Lx)
}

# DemoDecomp passes a flat vector of parameters; reshape it to age x cause,
# sum across causes to get all-cause rates, and return e0.
make_e0_fun <- function(sex) {
  function(pars) {
    m <- matrix(pars, nrow = length(age_labels))
    e0_from_rates(rowSums(m), sex)
  }
}

# ---- Run one comparison -----------------------------------------------------
decompose_h <- function(label, year1, sex1, year2, sex2, sex_label) {
  m1 <- rate_matrix(year1, sex1)
  m2 <- rate_matrix(year2, sex2)
  # For the sex gap, use a both-sexes a0 so neither sex's formula is favoured
  f  <- make_e0_fun(if (sex1 == sex2) sex1 else "Both sexes")
  contrib <- horiuchi(f, c(m1), c(m2), N = 50)
  tibble(
    comparison   = label,
    sex          = sex_label,
    age_group    = rep(age_labels, times = length(causes)),
    cause_group  = rep(causes, each = length(age_labels)),
    contribution = contrib,
    e0_1_abridged = f(c(m1)),
    e0_2_abridged = f(c(m2))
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

results <- bind_rows(Map(
  decompose_h, comparisons$label, comparisons$year1, comparisons$sex1,
  comparisons$year2, comparisons$sex2, comparisons$sex
)) %>%
  mutate(age_group = factor(age_group, levels = age_labels))

write.csv(results, "data/processed/horiuchi_age_cause.csv", row.names = FALSE)

# ---- Checks and summaries ---------------------------------------------------
arriaga <- read.csv("data/processed/arriaga_age_cause.csv")

sink("data/processed/horiuchi_checks.txt")

cat("Check 1: decomposition total vs abridged change in e0, and vs StatCan's\n",
    "published complete life table change (from the Arriaga output).\n\n")
published <- arriaga %>% group_by(comparison, sex) %>%
  summarise(published_change = round(first(e0_2) - first(e0_1), 3),
            .groups = "drop")
print(as.data.frame(results %>%
  group_by(comparison, sex) %>%
  summarise(abridged_change = round(first(e0_2_abridged) -
                                      first(e0_1_abridged), 3),
            decomposed = round(sum(contribution), 3), .groups = "drop") %>%
  left_join(published, by = c("comparison", "sex"))))

cat("\nContribution by cause group (years of e0): Both sexes and sex gap\n\n")
by_cause <- results %>%
  filter(sex %in% c("Both sexes", "Female minus male")) %>%
  group_by(comparison, cause_group) %>%
  summarise(years = round(sum(contribution), 3), .groups = "drop") %>%
  pivot_wider(names_from = comparison, values_from = years)
print(as.data.frame(by_cause), right = FALSE)

cat("\nCheck 2: additivity. (2019 to 2021) + (2021 to 2024) vs (2019 to 2024),",
    "Both sexes\n\n")
print(as.data.frame(by_cause %>%
  transmute(cause_group,
            sum_of_parts = `2019 to 2021` + `2021 to 2024`,
            direct = `2019 to 2024`,
            difference = round(sum_of_parts - direct, 3))), right = FALSE)

cat("\nSensitivity: Horiuchi vs Arriaga by cause group, Both sexes\n\n")
print(as.data.frame(results %>%
  filter(sex == "Both sexes") %>%
  group_by(comparison, cause_group) %>%
  summarise(horiuchi = round(sum(contribution), 3), .groups = "drop") %>%
  left_join(arriaga %>% filter(sex == "Both sexes") %>%
              group_by(comparison, cause_group) %>%
              summarise(arriaga = round(sum(contribution), 3),
                        .groups = "drop"),
            by = c("comparison", "cause_group"))), right = FALSE)

cat("\nContribution by cause group (years of e0), Males and Females\n\n")
print(as.data.frame(results %>%
  filter(sex %in% c("Males", "Females")) %>%
  group_by(sex, comparison, cause_group) %>%
  summarise(years = round(sum(contribution), 3), .groups = "drop") %>%
  pivot_wider(names_from = c(sex, comparison), values_from = years)),
  right = FALSE)
sink()

cat("Wrote data/processed/horiuchi_age_cause.csv and horiuchi_checks.txt\n")
