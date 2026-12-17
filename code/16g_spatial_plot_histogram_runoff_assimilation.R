# Generate Fig. 9, and 10 for the manuscript

library(data.table)
library(ggplot2)
source('src/palettes.R')
source('src/graphics.R')
source('src/themes.R')


# Load data
d <- fread("./output/experiment4_routed_discharge.csv")
swot <- fread("./data/preprocessed/swot.csv")

# 2. Reshape SWOT cleanly (assuming the first column is date)
date_col_name <- names(swot)[1]
swot_long <- melt(swot, id.vars = date_col_name, variable.name = "gauge", value.name = "swot_cms")
setnames(swot_long, date_col_name, "date")

# 3. Standardize types explicitly to prevent faulty joins
d[, date := as.Date(date)]
swot_long[, date := as.Date(date)]

d[, gauge := as.character(gauge)]
swot_long[, gauge := as.character(gauge)]

# Remove any accidental duplicates in SWOT long format before merging
swot_long <- unique(swot_long, by = c("date", "gauge"))

# 4. Merge datasets
d <- merge(d, swot_long, by = c("date", "gauge"), all.x = FALSE)
d <- d[!is.na(swot_cms)]

# 5. Calculate innovation and assign seasons
d[, innov := log(pmax(swot_cms, 0.01) / pmax(prior_cms, 0.01))]

month_to_season <- c(
  "12" = "Winter", "1" = "Winter", "2" = "Winter",
  "3" = "Spring", "4" = "Spring", "5" = "Spring",
  "6" = "Summer", "7" = "Summer", "8" = "Summer",
  "9" = "Fall", "10" = "Fall", "11" = "Fall"
)

d[, season := factor(month_to_season[as.character(month(date))], 
                     levels = c("Winter", "Spring", "Summer", "Fall"))]

# 6. Compute summary statistics per season for text annotations
stats <- d[, .(
  n = .N,
  med = median(innov),
  pos_pct = mean(innov > 0)
), by = season]

stats[, label_text := sprintf("n = %d\nmedian = %+.2f\npositive = %.0f%%", 
                              n, med, pos_pct * 100)]

# 7. Plotting parameters
INK <- "#0b0b0b"
MUTED <- "#52514e"
BAR <- "grey"

bins <- seq(-4, 4, length.out = 41)
d[, innov_clipped := pmax(pmin(innov, 4), -4)]

# Generate 2x2 Seasonal Plot matching Python layout
p <- ggplot(d, aes(x = innov_clipped)) +
  geom_histogram(breaks = bins, fill = BAR, color = "white", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = INK, linewidth = 0.5) +
  geom_vline(xintercept = -log(5), color = MUTED, linetype = "dashed", linewidth = 0.5) +
  geom_vline(xintercept = log(5), color = MUTED, linetype = "dashed", linewidth = 0.5) +
  # Centered stats text block (or positioned safely at x = 2.3, y = Inf)
  geom_text(data = stats, aes(x = 2.2, y = Inf, label = label_text),
            hjust = 0, vjust = 1.15, size = 3, color = MUTED, lineheight = 1.1, inherit.aes = FALSE) +
  facet_wrap(~season, ncol = 2) +
  scale_x_continuous(limits = c(-4, 4), breaks = c(-4, -2, 0, 2, 4)) +
  scale_y_continuous(breaks = scales::breaks_pretty(integer = TRUE)) +
  labs(
    x = "ln(SWOT / prior)",
    y = "SWOT observations"
  ) +
  theme_matplotlib +
  theme(
    # Center the facet strip title horizontally (hjust = 0.5)
    strip.background = element_blank(),
    strip.text = element_text(hjust = 0.5, size = 11, color = INK, face = "bold"),
    axis.text = element_text(color = MUTED, size = 9),
    axis.title = element_text(color = INK, size = 10),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.6, fill = NA)
  )
p
# Save figure with publication-ready dimensions and 300 DPI
ggsave("./fig/16g_hist_innovations_seasonal.png", plot = p, width = 7.2, height = 6.0, dpi = 300)

factor5_summary <- d[, .(
  Total = .N,
  Below_factor_5 = sum(innov_clipped < -log(5), na.rm = TRUE),
  Within_factor_5 = sum(
    innov_clipped >= -log(5) &
      innov_clipped <= log(5), na.rm = TRUE
  ),
  Above_factor_5 = sum(innov_clipped > log(5), na.rm = TRUE)
), by = season]

factor5_summary[, `:=`(
  Below_pct = round(100 * Below_factor_5 / Total, 2),
  Within_pct = round(100 * Within_factor_5 / Total, 2),
  Above_pct = round(100 * Above_factor_5 / Total, 2)
)]

print(factor5_summary)

# Print summary to console
cat("\nSeasonal Innovation Statistics:\n")
print(d[, .(
  count = .N,
  mean = round(mean(innov), 3),
  sd = round(sd(innov), 3),
  min = round(min(innov), 3),
  `25%` = round(quantile(innov, 0.25), 3),
  `50%` = round(median(innov), 3),
  `75%` = round(quantile(innov, 0.75), 3),
  max = round(max(innov), 3)
), by = season])



#Sptial plot------------------------------------------------------------------

library(tidyverse)
library(lubridate)
library(data.table)
library(ggplot2)
library(sf)
library(concaveman)

# 1. Read Data and Shapefile ----------------------------------------------
data <- fread("./output/fig9_runoff_baseflow_seasonal.csv") # or your csv path
shapefile_path <- "./data/raw/ohio_basin/Ohio_basin.shp"
shapefile <- st_read(shapefile_path)

# Recode season names to match your target layout ("Winter", "Spring", "Summer", "Fall")
data[, season := fcase(
  season %in% c("DJF", "Winter"), "Winter",
  season %in% c("MAM", "Spring"), "Spring",
  season %in% c("JJA", "Summer"), "Summer",
  season %in% c("SON", "Fall"), "Fall"
)]
data$season <- factor(data$season, levels = c("Winter", "Spring", "Summer", "Fall"))

# Filter updated data
plot_data <- data[updated == "TRUE"]

# 2. Create Trimmed Shapefile Boundary (Concave Hull + Buffer) -----------
plot_sf <- st_as_sf(unique(plot_data[, .(lon, lat)]), coords = c("lon", "lat"), crs = 4326, remove = FALSE)
hull <- concaveman(plot_sf)
hull_buffered <- st_buffer(hull, dist = 0.05)
trimmed_shape <- st_intersection(shapefile, hull_buffered)

# 3. Plot matching your target style --------------------------------------

summary(plot_data)
ggplot(plot_data, aes(x = lon, y = lat, fill = diff_mm)) +
  geom_tile() +
  geom_sf(data = trimmed_shape, inherit.aes = FALSE, fill = NA, color = "black", size = 0.5) + 
  facet_wrap(~season) + 
  scale_fill_gradient2(
    low = "#B2182B", 
    mid = "white", 
    high = "#2166AC",
    midpoint = 0, 
    breaks = scales::breaks_extended(n = 6), 
    na.value = "black"
  ) + 
  labs(
    x = NULL, 
    y = NULL, 
    fill = "Runoff + Baseflow (mm/season)" # Single source of truth for the legend title
  ) + 
  coord_sf(crs = 4326) +
  theme_bw(base_size = 12) + 
  theme(
    plot.title = element_text(hjust = 0.3, size = 11, face = "bold"),
    legend.position = "bottom", 
    legend.direction = "horizontal",
    legend.key.width = unit(1.6, "cm"),
    legend.key.height = unit(0.3, "cm"), 
    legend.spacing = unit(0.1, "cm"),
    legend.text = element_text(size = 10), 
    legend.title = element_text(hjust = 0.5, size = 10, face = "bold"), # Adjusted font size for clean fit
    legend.justification = "center", 
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size = 12, face = "bold"), 
    panel.border = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_blank(), 
    axis.ticks = element_blank(), 
    panel.spacing = unit(0, "lines")
  ) + 
  guides(fill = guide_colourbar(direction = "horizontal", title.position = "top", label.position = "bottom"))

ggsave("./fig/16d_plot_spat_runoff_baseflow_seasonal_cum_diff_rev1.png",
       width = 4.7, height = 5.3, units = "in", dpi = 600)

###############################################################################
