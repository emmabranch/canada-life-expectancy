# =============================================================================
# 10_epi_measures.R
# Project: Where the years went (Canadian life expectancy decomposition)
# Author:  Emma Branch
#
# Purpose:
#   Epidemiological measures that complement the decomposition:
#
#   1. Age-standardized mortality rates (ASMRs) per 100,000 by cause group,
#      sex, and year (2000 to 2024), direct method, standard population =
#      Canada 2021 (both sexes), matching the standard Statistics Canada uses
#      for its own ASMRs in the 2024 deaths release (The Daily, 13 January
#      2026). The standard is derived from StatCan's own 2021 deaths and
#      age-specific rates in 13-10-0392-01 (population = deaths / rate), so it
#      may differ slightly from one built from population estimates.
#      95% confidence intervals use the gamma method (Fay and Feuer 1997).
#      Rate ratios compare 2021 and 2024 with 2019, with 95% confidence
#      intervals from the log-normal approximation.
#
#   2. Cause-deleted life tables: life expectancy at birth if deaths from one
#      cause group were removed, assuming independence of competing risks
#      (Preston, Heuveline, and Guillot 2001, chapter 4). Also a grid of
#      partial reductions (0% to 100%) for the site's "What if?" slider.
#
#   3. Lifespan variation: life disparity (e-dagger; Vaupel and Canudas-Romo
#      2003) and Keyfitz's entropy (H = e-dagger / e0), from StatCan's
#      single-year complete life tables, Canada and nine provinces,
#      1980 to 2024.
#
#   4. Years of life lost (YLL) by cause group, 2019, 2021, and 2024: deaths
#      times remaining life expectancy at the midpoint of the age group, using
#      the 2019 Canadian life table for the same sex as the reference.
#
# Inputs:  data/raw/13100392_deaths_by_cause.rds
#          data/raw/13100837_life_tables.rds
#          data/processed/deaths_by_cause_group.csv
# Outputs: data/processed/asmr_by_cause.csv
#          data/processed/asmr_rate_ratios.csv
#          data/processed/cause_deleted_e0.csv
#          data/processed/whatif_grid.csv
#          data/processed/lifespan_variation.csv
#          data/processed/yll_by_cause.csv
#          data/processed/epi_measures_checks.txt
#
# Run from the project root.
# =============================================================================

library(dplyr)
library(tidyr)

age_labels <- c("under 1 year", "1 to 4 years",
                paste(seq(5, 85, by = 5), "to", seq(9, 89, by = 5), "years"),
                "90 years and over")
n_width <- c(1, 4, rep(5, 17), NA)

# ---- Deaths, population at risk, and cause-specific rates ------------------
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
  filter(age_group %in% age_labels) %>%
  left_join(rates_all, by = c("year", "sex", "age_group")) %>%
  # Population at risk implied by StatCan's all-cause rate
  mutate(pop = ifelse(rate_all > 0, total / rate_all, NA_real_),
         age_group = factor(age_group, levels = age_labels))

pops <- deaths %>% distinct(year, sex, age_group, pop, total)

# ---- 1. Age-standardized mortality rates ------------------------------------
std <- pops %>% filter(year == 2021, sex == "Both sexes") %>%
  transmute(age_group, w = pop / sum(pop))

# Fay and Feuer (1997) gamma interval for a directly standardized rate
fay_feuer <- function(d, p, w, alpha = 0.05) {
  ok <- !is.na(p) & p > 0
  d <- d[ok]; p <- p[ok]; w <- w[ok]
  y  <- sum(w * d / p)            # standardized rate (per person)
  v  <- sum((w / p)^2 * d)        # its variance
  wm <- max(w / p)
  lower <- if (y == 0) 0 else
    v / (2 * y) * qchisq(alpha / 2, 2 * y^2 / v)
  upper <- (v + wm^2) / (2 * (y + wm)) *
    qchisq(1 - alpha / 2, 2 * (y + wm)^2 / (v + wm^2))
  c(rate = y, var = v, lower = lower, upper = upper)
}

asmr <- deaths %>%
  left_join(std, by = "age_group") %>%
  group_by(year, sex, cause_group) %>%
  summarise(deaths_total = sum(deaths),
            res = list(fay_feuer(deaths, pop, w)), .groups = "drop") %>%
  mutate(asmr  = sapply(res, `[`, "rate")  * 1e5,
         var   = sapply(res, `[`, "var")   * 1e10,
         lower = sapply(res, `[`, "lower") * 1e5,
         upper = sapply(res, `[`, "upper") * 1e5) %>%
  select(-res)

# All causes combined, for reference
asmr_all <- pops %>%
  left_join(std, by = "age_group") %>%
  group_by(year, sex) %>%
  summarise(res = list(fay_feuer(total, pop, w)), .groups = "drop") %>%
  mutate(cause_group = "All causes",
         asmr  = sapply(res, `[`, "rate")  * 1e5,
         var   = sapply(res, `[`, "var")   * 1e10,
         lower = sapply(res, `[`, "lower") * 1e5,
         upper = sapply(res, `[`, "upper") * 1e5) %>%
  select(-res)

asmr <- bind_rows(asmr, asmr_all)
write.csv(asmr %>% select(-var), "data/processed/asmr_by_cause.csv",
          row.names = FALSE)

# Rate ratios versus 2019 (log-normal approximation)
base <- asmr %>% filter(year == 2019) %>%
  select(sex, cause_group, asmr_2019 = asmr, var_2019 = var)
rr <- asmr %>% filter(year %in% c(2021, 2024)) %>%
  left_join(base, by = c("sex", "cause_group")) %>%
  filter(asmr_2019 > 0, asmr > 0) %>%
  mutate(rate_ratio = asmr / asmr_2019,
         se_log = sqrt(var / asmr^2 + var_2019 / asmr_2019^2),
         rr_lower = exp(log(rate_ratio) - 1.96 * se_log),
         rr_upper = exp(log(rate_ratio) + 1.96 * se_log)) %>%
  select(year, sex, cause_group, asmr_2019, asmr, rate_ratio,
         rr_lower, rr_upper)
write.csv(rr, "data/processed/asmr_rate_ratios.csv", row.names = FALSE)

# ---- 2. Cause-deleted life tables -------------------------------------------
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

rates_by_cause <- deaths %>%
  mutate(m = ifelse(is.na(pop), 0, deaths / pop)) %>%
  arrange(year, sex, cause_group, age_group)

all_cause_m <- function(yr, sx) {
  pops %>% filter(year == yr, sex == sx) %>% arrange(age_group) %>%
    mutate(m = total / pop) %>% pull(m)
}
cause_m <- function(yr, sx, cause) {
  rates_by_cause %>% filter(year == yr, sex == sx, cause_group == cause) %>%
    arrange(age_group) %>% pull(m)
}

causes <- sort(unique(deaths$cause_group))
grid <- expand_grid(year = c(2019, 2021, 2024),
                    sex = c("Both sexes", "Males", "Females"),
                    cause_group = causes)
cause_deleted <- grid %>%
  rowwise() %>%
  mutate(e0 = e0_from_rates(all_cause_m(year, sex), sex),
         e0_deleted = e0_from_rates(all_cause_m(year, sex) -
                                      cause_m(year, sex, cause_group), sex),
         gain = e0_deleted - e0) %>%
  ungroup()
write.csv(cause_deleted, "data/processed/cause_deleted_e0.csv",
          row.names = FALSE)

# Grid for the "What if?" slider: 2024, each cause reduced by 0% to 100%
whatif <- expand_grid(sex = c("Both sexes", "Males", "Females"),
                      cause_group = causes,
                      reduction = seq(0, 1, by = 0.1)) %>%
  rowwise() %>%
  mutate(e0 = e0_from_rates(all_cause_m(2024, sex) -
                              reduction * cause_m(2024, sex, cause_group),
                            sex)) %>%
  ungroup() %>%
  group_by(sex, cause_group) %>%
  mutate(gain = e0 - e0[reduction == 0]) %>%
  ungroup()
write.csv(whatif, "data/processed/whatif_grid.csv", row.names = FALSE)

# ---- 3. Lifespan variation (e-dagger and entropy) ---------------------------
lt <- readRDS("data/raw/13100837_life_tables.rds") %>%
  filter(as.character(Element) %in% c(
    "Number of survivors at age x (lx)",
    "Number of deaths between age x and x+1 (dx)",
    "Life expectancy (in years) at age x (ex)")) %>%
  transmute(geo = as.character(GEO), year = as.integer(REF_DATE),
            sex = as.character(Sex),
            age = as.integer(sub(" .*", "", as.character(`Age group`))),
            element = sub(".*\\((..)\\)$", "\\1", as.character(Element)),
            value = VALUE) %>%
  pivot_wider(names_from = element, values_from = value) %>%
  arrange(geo, sex, year, age)

# e-dagger = sum over ages of (deaths at age x / radix) x (average remaining
# life expectancy over the interval), using the mean of ex and e(x+1)
lifespan <- lt %>%
  group_by(geo, sex, year) %>%
  filter(!anyNA(c(lx, dx, ex))) %>%
  summarise(e0 = first(ex),
            edagger = sum(dx / first(lx) *
                            c((ex[-n()] + ex[-1]) / 2, ex[n()])),
            dx_check = sum(dx) / first(lx), .groups = "drop") %>%
  mutate(entropy = edagger / e0)
write.csv(lifespan %>% select(-dx_check),
          "data/processed/lifespan_variation.csv", row.names = FALSE)

# ---- 4. Years of life lost --------------------------------------------------
midpoints <- c(0, 2, seq(7, 87, by = 5), 92)
ref_ex <- lt %>% filter(geo == "Canada", year == 2019, age %in% midpoints) %>%
  mutate(age_group = factor(age_labels[match(age, midpoints)],
                            levels = age_labels)) %>%
  select(sex, age_group, ref_ex = ex)

yll <- deaths %>%
  filter(year %in% c(2019, 2021, 2024)) %>%
  left_join(ref_ex, by = c("sex", "age_group")) %>%
  group_by(year, sex, cause_group) %>%
  # yll is computed before deaths is overwritten by its total (summarise
  # evaluates in order, so the order of these two lines matters)
  summarise(yll = sum(deaths * ref_ex), deaths = sum(deaths),
            .groups = "drop")
# Population totals, once per year and sex
pop_tot <- pops %>% group_by(year, sex) %>%
  summarise(pop_total = sum(pop, na.rm = TRUE), .groups = "drop")
yll <- yll %>%
  left_join(pop_tot, by = c("year", "sex")) %>%
  mutate(yll_per_100k = yll / pop_total * 1e5,
         yll_per_death = yll / deaths)
write.csv(yll, "data/processed/yll_by_cause.csv", row.names = FALSE)

# ---- Checks and summaries ---------------------------------------------------
fmt <- function(df) as.data.frame(df %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))))

sink("data/processed/epi_measures_checks.txt")
cat("Check 1: standard population weights sum to 1:", sum(std$w), "\n")
cat("Check 2: life table deaths sum to radix (should all be ~1): range",
    range(lifespan$dx_check), "\n")
cat("Check 3: abridged e0 vs published e0, Canada (cause-deleted inputs)\n")
print(fmt(cause_deleted %>% distinct(year, sex, e0) %>%
  left_join(lifespan %>% filter(geo == "Canada") %>%
              select(year, sex, published_e0 = e0), by = c("year", "sex"))))

cat("\nASMR per 100,000 with 95% CI, Both sexes, 2019, 2021, 2024\n\n")
print(fmt(asmr %>% filter(sex == "Both sexes", year %in% c(2019, 2021, 2024)) %>%
  select(cause_group, year, asmr, lower, upper) %>% arrange(cause_group, year)),
  right = FALSE)

cat("\nRate ratios vs 2019, Both sexes\n\n")
print(fmt(rr %>% filter(sex == "Both sexes") %>%
  select(cause_group, year, rate_ratio, rr_lower, rr_upper) %>%
  arrange(cause_group, year)), right = FALSE)

cat("\nCause-deleted gain in e0 (years), 2024\n\n")
print(fmt(cause_deleted %>% filter(year == 2024) %>%
  select(sex, cause_group, gain) %>%
  pivot_wider(names_from = sex, values_from = gain) %>%
  arrange(desc(`Both sexes`))), right = FALSE)

cat("\nLifespan variation, Canada\n\n")
print(fmt(lifespan %>% filter(geo == "Canada",
                              year %in% c(1980, 2000, 2010, 2019:2024)) %>%
  select(sex, year, e0, edagger, entropy) %>% arrange(sex, year)))

cat("\nYears of life lost per 100,000, Both sexes\n\n")
print(fmt(yll %>% filter(sex == "Both sexes") %>%
  select(cause_group, year, yll_per_100k) %>%
  pivot_wider(names_from = year, values_from = yll_per_100k) %>%
  arrange(desc(`2024`))), right = FALSE)
sink()

cat("Wrote the epi measure tables and epi_measures_checks.txt in",
    "data/processed/\n")
