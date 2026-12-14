# Where the years went

What moved life expectancy in Canada, 2019 to 2024. A demographic decomposition of Statistics Canada life tables and deaths by cause: which causes of death and which ages added years to life expectancy at birth, which took them away, and how this differed by sex and province, with confidence intervals and a sensitivity analysis for the rise in deaths with an ill-defined cause.

**Live site:** https://emmabranch.github.io/canada-life-expectancy/ · **More projects:** [github.com/emmabranch](https://github.com/emmabranch)

![Hourglass motif](images/motif.svg)

> This is a personal project. It is not affiliated with or endorsed by Statistics Canada. 2024 data are preliminary. Life expectancy summarizes one year's death rates and is not a forecast for any person.

## What it does

- Downloads Statistics Canada's single-year complete life tables (13-10-0837-01) and deaths by grouped cause (13-10-0392-01) with the cansim package.
- Combines 142 nested causes into 14 mutually exclusive groups, with ill-defined causes (ICD-10 R00 to R99) kept as their own group.
- Decomposes changes in life expectancy at birth by single year of age (Arriaga), for Canada and nine provinces, and by age group and cause (Horiuchi continuous decomposition, DemoDecomp).
- Compares 2019 to 2021, 2021 to 2024, 2019 to 2024, and the female minus male gap in 2019 and 2024.
- Estimates 95% confidence intervals by Monte Carlo simulation of death counts (1,000 Poisson draws).
- Runs a sensitivity analysis that reassigns ill-defined deaths proportionally, or to injuries at ages 15 to 64.
- Adds age-standardized death rates with gamma confidence intervals, rate ratios compared with 2019, years of life lost, cause-deleted life tables, and lifespan variation (e-dagger).
- Publishes a Quarto site with Observable JS charts, a "What if?" calculator for changing death rates by cause, and a "Your numbers" page with remaining life expectancy and icon arrays.

## Data and licences

| Source | Use | Licence or terms |
|---|---|---|
| Statistics Canada, table 13-10-0837-01, life expectancy and other elements of the complete life table, single-year estimates | Life tables for Canada and nine provinces, 1980 to 2024 | Statistics Canada Open Licence. Adapted from Statistics Canada; this does not constitute an endorsement by Statistics Canada of this product. |
| Statistics Canada, table 13-10-0392-01, deaths and age-specific mortality rates, by selected grouped causes | Deaths and rates by cause, age group, and sex, Canada, 2000 to 2024 | Statistics Canada Open Licence (as above) |

- **Code:** MIT licence (see [`LICENSE`](LICENSE)).
- **Text, charts, and the derived tables in `data/processed/`:** CC BY 4.0, credit Emma Branch. The underlying data belong to Statistics Canada and carry the attribution above.

## How to reproduce

Requires R (4.3 or later) with cansim, dplyr, tidyr, DemoDecomp, and parallel, and Quarto.

In Terminal, from the project folder:

```bash
Rscript R/01_download.R                # Statistics Canada tables (raw files go to data/raw/)
Rscript R/02_describe_tables.R         # table dimensions
Rscript R/03_cause_groups.R            # 14 cause groups and checks
Rscript R/04_check_other_causes.R      # what is in "All other causes"
Rscript R/05_arriaga.R                 # Arriaga by age (and cause, for comparison)
Rscript R/06_horiuchi.R                # Horiuchi by age and cause
Rscript R/07_illdefined_sensitivity.R  # ill-defined causes sensitivity analysis
Rscript R/08_confidence_intervals.R    # Monte Carlo confidence intervals (several minutes)
Rscript R/09_provinces.R               # provincial Arriaga by age
Rscript R/10_epi_measures.R            # ASMRs, rate ratios, YLL, cause-deleted, lifespan variation
Rscript R/11_export_rates.R            # rates for the What if? calculator
Rscript R/12_site_tables.R             # small tables for the site
Rscript R/13_export_life_tables.R      # life tables for Your numbers
Rscript R/14_banner.R                  # hero stripes from yearly e0 changes
quarto render
```

Downloads go to `data/raw/` (excluded from Git). Results go to `data/processed/`, which is kept in Git so the site can offer them as downloads. Each script writes a checks file next to its results.

## Limitations

- 2024 data are preliminary, and some 2024 deaths were still under investigation when the data were released.
- The rise in ill-defined causes means injury causes are probably undercounted in 2024; the sensitivity analysis gives a range, not a correction.
- Cause contributions use an abridged life table, so they sum to a slightly different total than the published change.
- Each death counts under one underlying cause only.
- The What if? calculator and cause-deleted life tables assume independent competing risks.
- Provincial results cover age only, and Prince Edward Island and the territories are not included.
- Decomposition shows where death rates changed, not why.

The full list is on the site's [Methods](https://emmabranch.github.io/canada-life-expectancy/methods.html#limitations) page.

## About me

I'm Emma Branch, an epidemiologist and data analyst in British Columbia, and a PhD candidate in Population and Public Health at the University of British Columbia. I've spent about 10 years working with health research data, including registry analytics, REDCap database design, data governance, and performance measurement. I mostly work in R, SAS, and SQL, and build reports and tools with Quarto, Shiny, leaflet, and Power BI. Lately I've been applying the same habits to environmental and ocean data, mostly because I like maps and fish.

[More projects](https://github.com/emmabranch) · [LinkedIn](https://www.linkedin.com/in/embranch/) · emma.branch@gmail.com
