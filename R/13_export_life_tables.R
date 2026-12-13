# =============================================================================
# 13_export_life_tables.R
# Project: Where the years went (Canadian life expectancy decomposition)
# Author:  Emma Branch
#
# Purpose:
#   Export a compact copy of Statistics Canada's single-year complete life
#   tables for the "Your numbers" page, which looks up remaining life
#   expectancy (ex) and the chance of surviving to later ages (from lx) for a
#   chosen age, sex, and province.
#
#   Only the years shown on the site (2019, 2021, 2024) and the two columns
#   the page needs (lx and ex) are kept, to keep the file small.
#
# Input:  data/raw/13100837_life_tables.rds (from 01_download.R)
# Output: data/processed/life_tables_site.csv
#   geo, sex, year, age (0 to 110, where 110 means 110 and over),
#   lx (survivors to exact age x, as a proportion of births),
#   ex (life expectancy at age x, in years)
#
# Source: Statistics Canada, table 13-10-0837-01 (Statistics Canada Open
#   Licence). 2024 values are preliminary.
#
# Run from the project root.
# =============================================================================

library(dplyr)
library(tidyr)

elements <- c(
  "Number of survivors at age x (lx)"        = "lx",
  "Life expectancy (in years) at age x (ex)" = "ex"
)

lt <- readRDS("data/raw/13100837_life_tables.rds") %>%
  filter(as.character(Element) %in% names(elements),
         as.integer(REF_DATE) %in% c(2019, 2021, 2024)) %>%
  transmute(
    geo     = as.character(GEO),
    sex     = as.character(Sex),
    year    = as.integer(REF_DATE),
    age     = as.integer(sub(" .*", "", as.character(`Age group`))),
    element = unname(elements[as.character(Element)]),
    value   = VALUE
  ) %>%
  pivot_wider(names_from = element, values_from = value) %>%
  arrange(geo, sex, year, age) %>%
  group_by(geo, sex, year) %>%
  # Divide by the radix (survivors at age 0) so lx is a proportion of births
  mutate(lx = lx / first(lx)) %>%
  ungroup() %>%
  mutate(lx = round(lx, 6), ex = round(ex, 2))

# ---- Checks ------------------------------------------------------------------
stopifnot(!anyNA(lt$ex), !anyNA(lt$lx))
stopifnot(all(lt$lx[lt$age == 0] == 1))
# lx must never increase with age
stopifnot(lt %>% group_by(geo, sex, year) %>%
            summarise(ok = all(diff(lx) <= 0), .groups = "drop") %>%
            pull(ok) %>% all())

write.csv(lt, "data/processed/life_tables_site.csv", row.names = FALSE)

cat("Wrote data/processed/life_tables_site.csv (", nrow(lt), "rows )\n")
cat("Geographies:", paste(unique(lt$geo), collapse = "; "), "\n")
cat("Ages:", min(lt$age), "to", max(lt$age), "\n")
cat("Check, Canada both sexes e0:\n")
print(lt %>% filter(geo == "Canada", sex == "Both sexes", age == 0) %>%
        select(year, ex))
