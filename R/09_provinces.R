# =============================================================================
# 09_provinces.R
# Project: Canadian life expectancy decomposition
# Author:  Emma Branch
#
# Purpose:
#   Age-only Arriaga decomposition of changes in life expectancy at birth
#   (e0) for Canada and the nine provinces in StatCan's single-year complete
#   life tables (13-10-0837-01; Prince Edward Island and the territories are
#   not included in that table). StatCan does not publish deaths by cause
#   and age for provinces, so there is no cause breakdown here.
#
#   Comparisons, by sex: 2019 to 2021, 2021 to 2024, and 2019 to 2024.
#   Results are summarised in five broad age bands: 0 to 14, 15 to 44,
#   45 to 64, 65 to 84, and 85 and over.
#
#   Framing note: results describe each province's own change over time.
#   They are not intended as a ranking of provinces.
#
# Inputs:  data/raw/13100837_life_tables.rds
# Outputs: data/processed/arriaga_provinces.csv
#          data/processed/arriaga_provinces_checks.txt
#
# Run from the project root.
# =============================================================================

library(dplyr)
library(tidyr)

elements <- c(
  "Number of survivors at age x (lx)"                       = "lx",
  "Number of life years lived between age x and x+1 (Lx)"   = "Lx",
  "Cumulative number of life years lived beyond age x (Tx)" = "Tx",
  "Life expectancy (in years) at age x (ex)"                = "ex",
  "Margin of error of the life expectancy (m.e.(ex))"       = "me_ex"
)

lt <- readRDS("data/raw/13100837_life_tables.rds") %>%
  filter(as.character(Element) %in% names(elements),
         as.integer(REF_DATE) %in% c(2019, 2021, 2024)) %>%
  transmute(
    geo     = as.character(GEO),
    year    = as.integer(REF_DATE),
    sex     = as.character(Sex),
    age     = as.integer(sub(" .*", "", as.character(`Age group`))),
    element = unname(elements[as.character(Element)]),
    value   = VALUE
  ) %>%
  pivot_wider(names_from = element, values_from = value) %>%
  arrange(geo, sex, year, age) %>%
  group_by(geo, sex, year) %>%
  mutate(radix = first(lx), lx = lx / radix, Lx = Lx / radix,
         Tx = Tx / radix) %>%
  ungroup() %>%
  mutate(age_band = cut(age, c(0, 15, 45, 65, 85, Inf), right = FALSE,
                        labels = c("0 to 14", "15 to 44", "45 to 64",
                                   "65 to 84", "85 and over")))

# ---- Arriaga by single year of age (as in 05_arriaga.R) --------------------
arriaga_age <- function(t1, t2) {
  stopifnot(identical(t1$age, t2$age))
  n <- nrow(t1)
  lx1 <- t1$lx; lx2 <- t2$lx
  direct <- lx1 * (t2$Lx / lx2 - t1$Lx / lx1)
  indirect <- c(dplyr::lead(t2$Tx)[-n] *
                  (lx1[-n] / lx2[-n] - lx1[-1] / lx2[-1]), 0)
  delta <- direct + indirect
  delta[n] <- lx1[n] * (t2$Tx[n] / lx2[n] - t1$Tx[n] / lx1[n])
  tibble(age = t1$age, age_band = t1$age_band, contribution = delta)
}

periods <- tibble(comparison = c("2019 to 2021", "2021 to 2024",
                                 "2019 to 2024"),
                  year1 = c(2019, 2021, 2019), year2 = c(2021, 2024, 2024))
runs <- expand_grid(geo = unique(lt$geo),
                    sex = c("Both sexes", "Males", "Females"), periods)

# Life tables with any missing value in lx, Lx, or Tx are skipped and listed
incomplete <- lt %>% group_by(geo, sex, year) %>%
  summarise(n_missing = sum(is.na(lx) | is.na(Lx) | is.na(Tx)),
            .groups = "drop") %>%
  filter(n_missing > 0)

results <- bind_rows(lapply(seq_len(nrow(runs)), function(j) {
  r  <- runs[j, ]
  t1 <- lt %>% filter(geo == r$geo, sex == r$sex, year == r$year1)
  t2 <- lt %>% filter(geo == r$geo, sex == r$sex, year == r$year2)
  if (anyNA(c(t1$lx, t1$Lx, t1$Tx, t2$lx, t2$Lx, t2$Tx))) return(NULL)
  arriaga_age(t1, t2) %>%
    group_by(age_band) %>%
    summarise(contribution = sum(contribution), .groups = "drop") %>%
    mutate(geo = r$geo, sex = r$sex, comparison = r$comparison,
           e0_1 = t1$ex[t1$age == 0], e0_2 = t2$ex[t2$age == 0],
           me_e0_1 = t1$me_ex[t1$age == 0], me_e0_2 = t2$me_ex[t2$age == 0])
}))

write.csv(results, "data/processed/arriaga_provinces.csv", row.names = FALSE)

# ---- Checks and summaries ---------------------------------------------------
geo_order <- c("Canada", "Newfoundland and Labrador", "Nova Scotia",
               "New Brunswick", "Quebec", "Ontario", "Manitoba",
               "Saskatchewan", "Alberta", "British Columbia")

sink("data/processed/arriaga_provinces_checks.txt")
cat("Check 1: life tables with missing values (skipped)\n")
print(as.data.frame(incomplete))

totals <- results %>%
  group_by(geo, sex, comparison) %>%
  summarise(e0_1 = first(e0_1), me_1 = first(me_e0_1),
            e0_2 = first(e0_2), me_2 = first(me_e0_2),
            published_change = round(first(e0_2) - first(e0_1), 2),
            decomposed = round(sum(contribution), 3), .groups = "drop") %>%
  mutate(difference = round(decomposed - published_change, 3),
         geo = factor(geo, levels = geo_order)) %>%
  arrange(sex, comparison, geo)

cat("\nCheck 2: decomposed total vs published change in e0 (max |difference|):",
    max(abs(totals$difference)), "\n")

cat("\nPublished e0 (with StatCan margin of error) and change, Both sexes\n\n")
print(as.data.frame(totals %>% filter(sex == "Both sexes") %>%
  select(comparison, geo, e0_1, me_1, e0_2, me_2, published_change)))

for (sx in c("Both sexes", "Males", "Females")) {
  cat("\nContribution by age band (years of e0),", sx, "\n\n")
  print(as.data.frame(results %>% filter(sex == sx) %>%
    mutate(geo = factor(geo, levels = geo_order),
           contribution = round(contribution, 3)) %>%
    select(comparison, geo, age_band, contribution) %>%
    pivot_wider(names_from = age_band, values_from = contribution) %>%
    arrange(comparison, geo)))
}
sink()

cat("Wrote data/processed/arriaga_provinces.csv and",
    "arriaga_provinces_checks.txt\n")
