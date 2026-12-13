# =============================================================================
# 07_illdefined_sensitivity.R
# Project: Canadian life expectancy decomposition
# Author:  Emma Branch
#
# Purpose:
#   Sensitivity analysis for ill-defined causes (ICD-10 R00-R99), which
#   tripled from 2019 to 2024 and are the largest single contributor in the
#   main Horiuchi decomposition (06_horiuchi.R). StatCan notes that R99 codes
#   include deaths pending coroner or medical examiner investigation, likely
#   to be recoded within one or two years. We rerun the decomposition with
#   ill-defined deaths redistributed to other causes in two ways:
#
#   A. Proportional: within each year, sex, and age group, ill-defined deaths
#      are shared across the other 13 cause groups in proportion to their
#      deaths (a common approach to redistributing ill-defined causes).
#   B. Injury-targeted: at ages 15 to 64, ill-defined deaths are shared only
#      among accidental poisoning, other unintentional injuries, and suicide
#      (the causes most often awaiting a coroner's finding). Under 15 and at
#      65 and over, scenario A is used. Infants are excluded from targeting
#      because ill-defined infant deaths include sudden infant death syndrome
#      (R95), which is not pending investigation in the same sense.
#
#   Together, A and B bracket a plausible range. The main analysis keeps
#   ill-defined causes as their own group.
#
#   The life table and decomposition code repeats 06_horiuchi.R so this script
#   runs on its own.
#
# Inputs:  data/raw/13100392_deaths_by_cause.rds
#          data/processed/deaths_by_cause_group.csv
# Outputs: data/processed/horiuchi_sensitivity.csv
#          data/processed/horiuchi_sensitivity_checks.txt
#
# Run from the project root.
# =============================================================================

library(DemoDecomp)
library(dplyr)
library(tidyr)

age_labels <- c("under 1 year", "1 to 4 years",
                paste(seq(5, 85, by = 5), "to", seq(9, 89, by = 5), "years"),
                "90 years and over")
n_width <- c(1, 4, rep(5, 17), NA)
target_ages <- paste(seq(15, 60, by = 5), "to", seq(19, 64, by = 5), "years")
injury_groups <- c("Accidental poisoning", "Other unintentional injuries",
                   "Suicide")

# ---- Inputs -----------------------------------------------------------------
rates_all <- readRDS("data/raw/13100392_deaths_by_cause.rds") %>%
  filter(as.character(Characteristics) ==
           "Age-specific mortality rate per 100,000 population",
         as.character(`Cause of death (ICD-10)`) ==
           "Total, all causes of death") %>%
  transmute(year = as.integer(REF_DATE), sex = as.character(Sex),
            age_group = sub("^Age at time of death, ", "",
                            as.character(`Age at time of death`)),
            rate_all = VALUE / 1e5)

deaths <- read.csv("data/processed/deaths_by_cause_group.csv",
                   check.names = FALSE) %>%
  filter(age_group %in% age_labels)

# ---- Redistribution ---------------------------------------------------------
# Share ill-defined deaths (R) among a set of recipient groups in proportion
# to their deaths. If recipients have no deaths, fall back to all groups.
redistribute <- function(df, targeted) {
  df %>%
    group_by(year, sex, age_group) %>%
    mutate(
      R = sum(deaths[cause_group == "Ill-defined causes"]),
      recipient = cause_group != "Ill-defined causes" &
        (!targeted | !(first(age_group) %in% target_ages) |
           cause_group %in% injury_groups),
      recipient = if (sum(deaths[recipient]) > 0) recipient else
        cause_group != "Ill-defined causes",
      deaths = case_when(
        cause_group == "Ill-defined causes" ~ 0,
        recipient ~ deaths + R * deaths / sum(deaths[recipient]),
        TRUE ~ deaths
      )
    ) %>%
    ungroup() %>%
    select(-R, -recipient)
}

scenarios <- list(
  "Main (ill-defined kept)"      = deaths,
  "A. Proportional"              = redistribute(deaths, targeted = FALSE),
  "B. Injury-targeted, 15 to 64" = redistribute(deaths, targeted = TRUE)
)

# ---- Life table and decomposition (as in 06_horiuchi.R) --------------------
e0_from_rates <- function(m, sex) {
  a0 <- function(m0) {
    if (sex == "Males")   return(0.045 + 2.684 * m0)
    if (sex == "Females") return(0.053 + 2.800 * m0)
    mean(c(0.045 + 2.684 * m0, 0.053 + 2.800 * m0))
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

run_scenario <- function(df, scenario_name) {
  cause_rates <- df %>%
    left_join(rates_all, by = c("year", "sex", "age_group")) %>%
    mutate(rate = ifelse(total > 0, rate_all * deaths / total, 0))
  causes <- sort(unique(cause_rates$cause_group))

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

  comparisons <- bind_rows(
    expand_grid(sex = c("Both sexes", "Males", "Females"),
                tibble(label = c("2019 to 2021", "2021 to 2024",
                                 "2019 to 2024"),
                       year1 = c(2019, 2021, 2019),
                       year2 = c(2021, 2024, 2024))) %>%
      mutate(sex1 = sex, sex2 = sex),
    tibble(sex = "Female minus male",
           label = c("Sex gap 2019", "Sex gap 2024"),
           year1 = c(2019, 2024), year2 = c(2019, 2024),
           sex1 = "Males", sex2 = "Females")
  )

  bind_rows(Map(function(label, year1, sex1, year2, sex2, sex_label) {
    m1 <- rate_matrix(year1, sex1)
    m2 <- rate_matrix(year2, sex2)
    f_sex <- if (sex1 == sex2) sex1 else "Both sexes"
    f <- function(pars) {
      e0_from_rates(rowSums(matrix(pars, nrow = length(age_labels))), f_sex)
    }
    tibble(
      scenario     = scenario_name,
      comparison   = label,
      sex          = sex_label,
      age_group    = rep(age_labels, times = length(causes)),
      cause_group  = rep(causes, each = length(age_labels)),
      contribution = horiuchi(f, c(m1), c(m2), N = 50)
    )
  }, comparisons$label, comparisons$year1, comparisons$sex1,
     comparisons$year2, comparisons$sex2, comparisons$sex))
}

results <- bind_rows(Map(run_scenario, scenarios, names(scenarios)))
write.csv(results, "data/processed/horiuchi_sensitivity.csv",
          row.names = FALSE)

# ---- Checks and summaries ---------------------------------------------------
sink("data/processed/horiuchi_sensitivity_checks.txt")

cat("Check 1: redistribution keeps total deaths unchanged (max absolute",
    "difference, should be ~0)\n")
for (s in names(scenarios)[-1]) {
  chk <- scenarios[[s]] %>% group_by(year, sex, age_group) %>%
    summarise(d = abs(sum(deaths) - first(total)), .groups = "drop")
  cat(" ", s, ":", signif(max(chk$d), 3), "\n")
}

cat("\nCheck 2: total change in e0 is the same in every scenario\n\n")
print(as.data.frame(results %>% group_by(scenario, comparison, sex) %>%
  summarise(total = round(sum(contribution), 3), .groups = "drop") %>%
  pivot_wider(names_from = scenario, values_from = total)))

for (cmp in c("2019 to 2021", "2021 to 2024", "2019 to 2024")) {
  cat("\nContribution by cause (years of e0), Both sexes,", cmp, "\n\n")
  print(as.data.frame(results %>%
    filter(sex == "Both sexes", comparison == cmp) %>%
    group_by(scenario, cause_group) %>%
    summarise(years = round(sum(contribution), 3), .groups = "drop") %>%
    pivot_wider(names_from = scenario, values_from = years)), right = FALSE)
}

for (sx in c("Males", "Females")) {
  cat("\nContribution by cause (years of e0),", sx, "2019 to 2024\n\n")
  print(as.data.frame(results %>%
    filter(sex == sx, comparison == "2019 to 2024") %>%
    group_by(scenario, cause_group) %>%
    summarise(years = round(sum(contribution), 3), .groups = "drop") %>%
    pivot_wider(names_from = scenario, values_from = years)), right = FALSE)
}

cat("\nContribution by cause (years of e0), sex gap 2024\n\n")
print(as.data.frame(results %>%
  filter(comparison == "Sex gap 2024") %>%
  group_by(scenario, cause_group) %>%
  summarise(years = round(sum(contribution), 3), .groups = "drop") %>%
  pivot_wider(names_from = scenario, values_from = years)), right = FALSE)
sink()

cat("Wrote data/processed/horiuchi_sensitivity.csv and",
    "horiuchi_sensitivity_checks.txt\n")
