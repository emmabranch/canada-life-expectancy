# =============================================================================
# 14_banner.R
# Make the home page hero background: one stripe per year, 1981 to 2024,
# coloured by the change in life expectancy at birth (Canada, both sexes) from
# the year before. Pale pink stripes are gains; red and dark red stripes are
# declines. 1980 has no stripe because the life tables start in 1980, so there
# is no earlier year to compare it with.
#
# Input:  data/processed/lifespan_variation.csv (made by R/10_epi_measures.R)
# Output: figures/banner_stripes.png (a picture of the yearly changes, in Git
#         so the site can show it)
#
# Run from the project folder, in Terminal:  Rscript R/14_banner.R
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

lv <- readr::read_csv("data/processed/lifespan_variation.csv", show_col_types = FALSE)
dir.create("figures", showWarnings = FALSE)

# Year-on-year change in e0 for Canada, both sexes
stripes <- lv |>
  filter(geo == "Canada", sex == "Both sexes") |>
  arrange(year) |>
  mutate(change = e0 - lag(e0)) |>
  filter(!is.na(change))

# Colour ramp in the project colours, from dark red (largest fall) through
# poppy red and bubblegum to light pink (largest gains). The limits cover the
# observed range (-0.64 in 2020 to +0.55 in 2023), with a little room.
banner <- ggplot(stripes, aes(x = year, y = 1, fill = change)) +
  geom_tile(width = 1) +
  scale_fill_gradientn(colours = c("#8C001B", "#E0002B", "#FFB8DA", "#FFD6E8"),
                       limits = c(-0.65, 0.45), oob = scales::squish, guide = "none") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  theme_void()

ggsave("figures/banner_stripes.png", banner, width = 16, height = 6, dpi = 150)

message("Saved figures/banner_stripes.png (", nrow(stripes), " years, ",
        min(stripes$year), " to ", max(stripes$year), ")")
message("Years with a decline: ",
        paste(stripes$year[stripes$change < 0], collapse = ", "))
