# =============================================================================
# 08_confidence_intervals.R
# Project: Canadian life expectancy decomposition
# Author:  Emma Branch
#
# Purpose:
#   95% confidence intervals for the Horiuchi decomposition (06_horiuchi.R)
#   by Monte Carlo simulation. In each of 1,000 runs, every death count (by
#   year, sex, age group, and cause group) is redrawn from a Poisson
#   distribution with mean equal to the observed count, rates are recomputed
#   with the same population at risk, and the decomposition is rerun. The
#   2.5th and 97.5th percentiles of the simulated contributions form the
#   interval (Andreev and Shkolnikov 2010 use a similar approach).
#
#   These intervals reflect random variation in death counts only. They do
#   not capture coding changes such as the rise in ill-defined causes, which
#   is handled by the sensitivity analysis in 07_illdefined_sensitivity.R.
#
#   Settings: 1,000 runs; Horiuchi integration steps N = 20 (the main
#   analysis uses N = 50; Check 1 compares the two). Runs in parallel on all
#   but one CPU core. Expect several minutes.
#
# Inputs:  data/raw/13100392_deaths_by_cause.rds
#          data/processed/deaths_by_cause_group.csv
#          data/processed/horiuchi_age_cause.csv
# Outputs: data/processed/horiuchi_ci_by_cause.csv
#          data/processed/horiuchi_ci_by_age.csv
#          data/processed/horiuchi_ci_checks.txt
#
# Run from the project root.
# =============================================================================

library(DemoDecomp)
library(dplyr)
library(tidyr)
library(parallel)

n_sims  <- 1000
n_steps <- 20
set.seed(20261211)

age_labels <- c("under 1 year", "1 to 4 years",
                paste(seq(5, 85, by = 5), "to", seq(9, 89, by = 5), "years"),
                "90 years and over")
n_width <- c(1, 4, rep(5, 17), NA)

# ---- Deaths and population at risk -----------------------------------------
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
  filter(age_group %in% age_labels, year %in% c(2019, 2021, 2024)) %>%
  left_join(rates_all, by = c("year", "sex", "age_group")) %>%
  # Population at risk implied by StatCan's all-cause rate
  mutate(pop = ifelse(rate_all > 0, total / rate_all, NA_real_))

causes <- sort(unique(deaths$cause_group))

# Array of deaths and population: one matrix (age x cause) per year and sex
key <- function(yr, sx) paste(yr, sx)
cells <- deaths %>% distinct(year, sex)
death_mats <- list(); pop_vecs <- list()
for (i in seq_len(nrow(cells))) {
  d <- deaths %>% filter(year == cells$year[i], sex == cells$sex[i]) %>%
    mutate(age_group = factor(age_group, levels = age_labels)) %>%
    arrange(age_group)
  k <- key(cells$year[i], cells$sex[i])
  death_mats[[k]] <- d %>% select(age_group, cause_group, deaths) %>%
    pivot_wider(names_from = cause_group, values_from = deaths) %>%
    select(all_of(causes)) %>% as.matrix()
  pop_vecs[[k]] <- d %>% distinct(age_group, pop) %>% pull(pop)
}

# ---- Life table (as in 06_horiuchi.R) ---------------------------------------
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

# Rates matrix from a deaths matrix; zero where population is missing
to_rates <- function(dmat, pop) {
  r <- dmat / pop
  r[!is.finite(r)] <- 0
  r
}

decomp_once <- function(d1, p1, d2, p2, f_sex, steps) {
  f <- function(pars) {
    e0_from_rates(rowSums(matrix(pars, nrow = length(age_labels))), f_sex)
  }
  horiuchi(f, c(to_rates(d1, p1)), c(to_rates(d2, p2)), N = steps)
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

# ---- Point estimates at N = 20 (for Check 1) --------------------------------
point <- lapply(seq_len(nrow(comparisons)), function(j) {
  cmp <- comparisons[j, ]
  k1 <- key(cmp$year1, cmp$sex1); k2 <- key(cmp$year2, cmp$sex2)
  f_sex <- if (cmp$sex1 == cmp$sex2) cmp$sex1 else "Both sexes"
  decomp_once(death_mats[[k1]], pop_vecs[[k1]],
              death_mats[[k2]], pop_vecs[[k2]], f_sex, n_steps)
})

# ---- Monte Carlo ------------------------------------------------------------
one_sim <- function(s) {
  # Redraw every death count once per run, shared by all comparisons
  sim_mats <- lapply(death_mats, function(m) {
    matrix(rpois(length(m), m), nrow = nrow(m), dimnames = dimnames(m))
  })
  lapply(seq_len(nrow(comparisons)), function(j) {
    cmp <- comparisons[j, ]
    k1 <- key(cmp$year1, cmp$sex1); k2 <- key(cmp$year2, cmp$sex2)
    f_sex <- if (cmp$sex1 == cmp$sex2) cmp$sex1 else "Both sexes"
    decomp_once(sim_mats[[k1]], pop_vecs[[k1]],
                sim_mats[[k2]], pop_vecs[[k2]], f_sex, n_steps)
  })
}

RNGkind("L'Ecuyer-CMRG")   # reproducible random streams across cores
set.seed(20261211)
n_cores <- max(1, detectCores() - 1)
cat("Running", n_sims, "simulations on", n_cores, "cores...\n")
t0 <- Sys.time()
sims <- mclapply(seq_len(n_sims), one_sim, mc.cores = n_cores)
cat("Finished in", round(difftime(Sys.time(), t0, units = "mins"), 1),
    "minutes\n")

# ---- Summarise --------------------------------------------------------------
n_age <- length(age_labels)
summarise_by <- function(j, collapse) {
  # collapse = "cause" sums over ages; "age" sums over causes
  to_vec <- function(v) {
    m <- matrix(v, nrow = n_age)
    if (collapse == "cause") colSums(m) else rowSums(m)
  }
  sim_mat <- sapply(sims, function(s) to_vec(s[[j]]))
  tibble(
    comparison = comparisons$label[j],
    sex        = comparisons$sex[j],
    group      = if (collapse == "cause") causes else age_labels,
    estimate   = to_vec(point[[j]]),
    lower_95   = apply(sim_mat, 1, quantile, 0.025),
    upper_95   = apply(sim_mat, 1, quantile, 0.975)
  )
}

ci_cause <- bind_rows(lapply(seq_len(nrow(comparisons)), summarise_by,
                             collapse = "cause")) %>%
  rename(cause_group = group)
ci_age <- bind_rows(lapply(seq_len(nrow(comparisons)), summarise_by,
                           collapse = "age")) %>%
  rename(age_group = group)
ci_total <- bind_rows(lapply(seq_len(nrow(comparisons)), function(j) {
  tot <- sapply(sims, function(s) sum(s[[j]]))
  tibble(comparison = comparisons$label[j], sex = comparisons$sex[j],
         estimate = sum(point[[j]]),
         lower_95 = quantile(tot, 0.025), upper_95 = quantile(tot, 0.975))
}))

write.csv(ci_cause, "data/processed/horiuchi_ci_by_cause.csv",
          row.names = FALSE)
write.csv(ci_age, "data/processed/horiuchi_ci_by_age.csv", row.names = FALSE)

# ---- Checks -----------------------------------------------------------------
main <- read.csv("data/processed/horiuchi_age_cause.csv") %>%
  group_by(comparison, sex, cause_group) %>%
  summarise(n50 = sum(contribution), .groups = "drop")

sink("data/processed/horiuchi_ci_checks.txt")
cat("Check 1: N = 20 vs N = 50 point estimates by cause (max absolute",
    "difference, years)\n")
cat(" ", signif(max(abs(ci_cause %>% left_join(main,
      by = c("comparison", "sex", "cause_group")) %>%
      mutate(d = estimate - n50) %>% pull(d))), 3), "\n")

cat("\nTotal change in e0 with 95% CI\n\n")
print(as.data.frame(ci_total %>% mutate(across(where(is.numeric), ~round(.x, 3)))))

for (cmp in c("2019 to 2021", "2021 to 2024", "2019 to 2024", "Sex gap 2024")) {
  sx <- if (grepl("Sex gap", cmp)) "Female minus male" else "Both sexes"
  cat("\nBy cause with 95% CI:", cmp, "(", sx, ")\n\n")
  print(as.data.frame(ci_cause %>% filter(comparison == cmp, sex == sx) %>%
    select(cause_group, estimate, lower_95, upper_95) %>%
    mutate(across(where(is.numeric), ~round(.x, 3)))), right = FALSE)
}
sink()

cat("Wrote horiuchi_ci_by_cause.csv, horiuchi_ci_by_age.csv, and",
    "horiuchi_ci_checks.txt in data/processed/\n")
