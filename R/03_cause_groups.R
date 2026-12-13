# =============================================================================
# 03_cause_groups.R
# Project: Canadian life expectancy decomposition (Arriaga method)
# Author:  Emma Branch
#
# Purpose:
#   Collapse the 142 nested causes in StatCan table 13-10-0392-01 into 14
#   mutually exclusive cause groups for the decomposition, then check that
#   the groups add up to all-cause deaths for every year, sex, and age group.
#
# Cause groups (agreed 11 Dec 2026):
#   Cancers; Heart diseases; Cerebrovascular diseases; Other circulatory
#   diseases; COVID-19; Influenza, pneumonia, and other acute lower
#   respiratory infections; Chronic lower respiratory diseases; Dementia and
#   Alzheimer's disease; Diabetes; Accidental poisoning; Other unintentional
#   injuries; Suicide; Ill-defined causes; All other causes.
#
# "Ill-defined causes" (ICD-10 chapter XVIII, R00-R99) was split out on
# 11 Dec 2026 after it tripled from 2019 to 2024. StatCan notes that R99
# codes include deaths pending coroner or medical examiner investigation,
# which are likely to be recoded within one or two years. It is kept as its
# own group, and a sensitivity analysis redistributes it across causes.
#
# Input:  data/raw/13100392_deaths_by_cause.rds (from 01_download.R)
# Output: data/processed/deaths_by_cause_group.csv
#         data/processed/cause_group_checks.txt
#
# Run from the project root.
# =============================================================================

library(dplyr)
library(tidyr)

raw <- readRDS("data/raw/13100392_deaths_by_cause.rds")

cause_col <- "Cause of death (ICD-10)"
hier_col  <- "Hierarchy for Cause of death (ICD-10)"
age_col   <- "Age at time of death"
stopifnot(all(c(cause_col, hier_col, age_col, "Sex", "Characteristics")
              %in% names(raw)))

# ---- Keep death counts only, with tidy column names ------------------------
deaths <- raw %>%
  filter(Characteristics == "Number of deaths") %>%
  transmute(
    year      = as.integer(REF_DATE),
    sex       = as.character(Sex),
    age_group = sub("^Age at time of death, ", "", as.character(.data[[age_col]])),
    cause     = as.character(.data[[cause_col]]),
    hierarchy = as.character(.data[[hier_col]]),
    deaths    = VALUE
  )

# ---- Define the groups from StatCan's own cause labels ---------------------
# Each entry lists the StatCan cause rows that make up the group. Where a
# group is a parent minus some of its children, the children are subtracted
# below. "All other causes" is the remainder after all named groups.
needed <- c(
  "Total, all causes of death", "Malignant neoplasms", "Diseases of heart",
  "Cerebrovascular diseases", "Major cardiovascular diseases", "COVID-19",
  "Influenza and pneumonia", "Other acute lower respiratory infections",
  "Chronic lower respiratory diseases", "Dementia", "Alzheimer's disease",
  "Diabetes mellitus",
  "Accidental poisoning and exposure to noxious substances",
  "Accidents (unintentional injuries)", "Intentional self-harm (suicide)",
  "Symptoms, signs and abnormal clinical and laboratory findings, not elsewhere classified"
)
missing <- setdiff(needed, unique(deaths$cause))
if (length(missing) > 0) stop("Cause labels not found: ",
                              paste(missing, collapse = "; "))

# Wide table: one column per needed StatCan cause, zero where no deaths
wide <- deaths %>%
  filter(cause %in% needed) %>%
  select(year, sex, age_group, cause, deaths) %>%
  pivot_wider(names_from = cause, values_from = deaths)

groups <- wide %>%
  transmute(
    year, sex, age_group,
    total = `Total, all causes of death`,
    `Cancers` = `Malignant neoplasms`,
    `Heart diseases` = `Diseases of heart`,
    `Cerebrovascular diseases` = `Cerebrovascular diseases`,
    `Other circulatory diseases` = `Major cardiovascular diseases` -
      `Diseases of heart` - `Cerebrovascular diseases`,
    `COVID-19` = coalesce(`COVID-19`, 0),
    `Influenza, pneumonia, and other acute lower respiratory infections` =
      `Influenza and pneumonia` + `Other acute lower respiratory infections`,
    `Chronic lower respiratory diseases` = `Chronic lower respiratory diseases`,
    `Dementia and Alzheimer's disease` = Dementia + `Alzheimer's disease`,
    `Diabetes` = `Diabetes mellitus`,
    `Accidental poisoning` =
      `Accidental poisoning and exposure to noxious substances`,
    `Other unintentional injuries` = `Accidents (unintentional injuries)` -
      `Accidental poisoning and exposure to noxious substances`,
    `Suicide` = `Intentional self-harm (suicide)`,
    `Ill-defined causes` =
      `Symptoms, signs and abnormal clinical and laboratory findings, not elsewhere classified`
  ) %>%
  mutate(`All other causes` = total - rowSums(across(-c(year, sex,
                                                        age_group, total))))

long <- groups %>%
  pivot_longer(-c(year, sex, age_group, total),
               names_to = "cause_group", values_to = "deaths")

# ---- Checks -----------------------------------------------------------------
sink("data/processed/cause_group_checks.txt")

cat("Check 1: no negative counts in any group (should be 0 rows)\n")
print(long %>% filter(deaths < 0), n = 50)

cat("\nCheck 2: missing values (should be 0 rows; '..' cells become NA)\n")
print(long %>% filter(is.na(deaths)) %>% count(cause_group), n = 50)

# Independent check: the top-level StatCan causes (direct children of the
# total in the hierarchy) should add up to the total. If they do, the
# hierarchy is exhaustive and our remainder group is well defined.
total_code <- deaths %>% filter(cause == "Total, all causes of death") %>%
  pull(hierarchy) %>% unique()
top_level <- deaths %>%
  filter(grepl(paste0("^", total_code, "\\.[0-9]+$"), hierarchy))
cat("\nTop-level StatCan causes (children of the total):\n")
cat(paste0("  ", unique(top_level$cause)), sep = "\n")
top_check <- top_level %>%
  group_by(year, sex, age_group) %>%
  summarise(sum_top = sum(deaths, na.rm = TRUE), .groups = "drop") %>%
  left_join(groups %>% select(year, sex, age_group, total),
            by = c("year", "sex", "age_group")) %>%
  mutate(diff = total - sum_top)
cat("\nCheck 3: total minus sum of top-level causes (summary of differences)\n")
print(summary(top_check$diff))

cat("\nCheck 4: cause rows with a blank label (hierarchy code and deaths)\n")
print(deaths %>% filter(is.na(cause) | cause == "NA",
                        age_group == "all ages", sex == "Both sexes") %>%
        select(year, hierarchy, deaths), n = 30)

cat("\nCheck 5: deaths with age not stated, by year (both sexes, all causes)\n")
print(groups %>% filter(sex == "Both sexes", age_group == "not stated") %>%
        select(year, total), n = 30)

cat("\nCheck 6: Canada, both sexes, all ages, 2019 and 2024, by group\n")
print(long %>% filter(sex == "Both sexes", age_group == "all ages",
                      year %in% c(2019, 2024)) %>%
        select(year, cause_group, deaths) %>%
        pivot_wider(names_from = year, values_from = deaths), n = 20)
sink()

# ---- Save -------------------------------------------------------------------
write.csv(long, "data/processed/deaths_by_cause_group.csv", row.names = FALSE)
cat("Wrote data/processed/deaths_by_cause_group.csv and cause_group_checks.txt\n")
