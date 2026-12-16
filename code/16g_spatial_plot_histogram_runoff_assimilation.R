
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

# 4. Merge datasets (strict join matching Python's behavior)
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

# Export processed CSV
# fwrite(d[, .(date, gauge, season, swot_cms, prior_cms, innov)], 
#        "output/innovations_seasonal.csv", 
#        dateTimeAs = "writeiso")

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


























library(data.table)
library(ggplot2)
library(tidyr)
library(dplyr)
library(sf)
library(stringr)

setwd('/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation')
source("src/main.R")

source('src/palettes.R')
source('src/graphics.R')
source('src/themes.R')

library(hydroGOF)
library(egcm)
library(reshape2)

# read data sets ----------------------------------------------------------

# read data sets ----------------------------------------------------------

# swot <- fread("/project/pi_kandread_umass_edu/swot-assimilation/data/swot.csv")
# open_loop <- fread("/project/pi_kandread_umass_edu/swot-assimilation/output/q_openloop.csv")
swot <- fread("/Users/rajani/Downloads/swot.csv")
open_loop <- fread("/Users/rajani/Downloads/swot_assimilation_results/results_updated/experiment4_routed_discharge.csv")

swot
open_loop
# contrib_grids_raw <- readRDS("/project/pi_kandread_umass_edu/swot-assimilation/data/routing_latlon/contrib_grids.rds")
# 
# 
# # pre_process and merge ---------------------------------------------------
# 
# # Assuming your data is in a data.table called dt
# area_per_cell_km2 <- 0.0366
# 
# contrib_area <- contrib_grids_raw[, .(num_grids = .N,
#                                       total_area_km2 = .N * area_per_cell_km2), by = station]
# 

setnames(swot, "V1", "date")
swot_long <- setDT(melt(swot, id.vars = c("date"), variable.name = "station", value.name = "swot"))

#setnames(open_loop, "V1", "date")
open_loop <- open_loop[date >= "2023-10-01" & date <= "2024-09-30"]
open_loop <- open_loop[, .(date, station = gauge, open_loop = prior_cms)]

#open_loop_long <- setDT(melt(open_loop, id.vars = c("date"), variable.name = "station", value.name = "open_loop"))


merge_data1 <- swot_long[open_loop, on = .(date, station)]
unique(merge_data1$station)
summary(merge_data1)

merge_data2 <- merge_data1[complete.cases(merge_data1), ]
unique(merge_data2$station)

# merge_data3 <- contrib_area[merge_data2, on = .(station)]
# 
# # Convert to mm/day
# merge_data3[, `:=` (
#   swot_mm_day      = (swot      * 86.4) / total_area_km2,
#   open_loop_mm_day = (open_loop * 86.4) / total_area_km2
# )]
# 
# summary(merge_data3)

# calculate the difference btw usgs and  ---------------------------------------------------

merge_data2[, `:=`(diff = swot - open_loop)]
merge_data2[, `:=`(rel_diff = (swot - open_loop)/open_loop)]
summary(merge_data2)

#seasonal
merge_data2[, month := month(date)]

# Define seasons
merge_data2[, season := fifelse(month %in% 3:5, "Spring",
                                fifelse(month %in% 6:8, "Summer",
                                        fifelse(month %in% 9:11, "Fall", "Winter")))]

str(merge_data2)
merge_data2[, season := factor(season, levels = c("Winter", "Spring", "Summer", "Fall"))]

merge_data_annual <- merge_data2[, .(mean_diff = mean(diff)), by = .(station)]
merge_data_seasonal <- merge_data2[, .(mean_diff = mean(diff), mean_reldiff = mean(rel_diff)), by = .(station, season)]

summary(merge_data_seasonal)

# Histogram of mean_diff centered at zero------------

ggplot(merge_data_seasonal, aes(x = mean_reldiff)) +
  geom_histogram(binwidth = 0.5, fill = "grey90", color = "black") +
  geom_vline(xintercept = 0, color = "red", linetype = "dashed", size = 0.5) + 
  facet_wrap(~season) + 
  lims(x = c(-15, 15)) + 
  #facet_wrap(~season, scales = "free") +
  labs(#title = "Histogram of mean_diff (Zero-Centered)",
    x = expression(Discharge~(m^3/s)),
    y = "Number of stations") +
  #
  theme(strip.background = element_blank(),
        strip.text = element_text(size = 12),
        axis.title.x = element_text(size = 11),      # X-axis title size
        axis.title.y = element_text(size = 11),      # Y-axis title size
        axis.text.x = element_text(size = 10),       # X-axis labels (tick labels)
        axis.text.y = element_text(size = 10))       # Y-axis labels (tick labels)

ggsave("./output/updated/paper_fig/16g_histogram_bin_0.5_rev1.png",
       width = 8, height = 5.5, units = "in", dpi = 600)


merge_data_seasonal[season == "Winter" & mean_reldiff >= 50]




library(data.table)

setDT(merge_data_seasonal)

station_changes <- merge_data_seasonal[
  ,
  .(
    positive = sum(mean_diff > 0, na.rm = TRUE),
    negative = sum(mean_diff < 0, na.rm = TRUE),
    zero     = sum(mean_diff == 0, na.rm = TRUE),
    total    = .N
  ),
  by = season
][
  ,
  `:=`(
    positive_pct = round(100 * positive / total, 1),
    negative_pct = round(100 * negative / total, 1)
  )
]

print(station_changes[order(season)])

#########################################################################


# SWOTQ- Openloop----------------------------------------


library(data.table)
library(lubridate)
library(ggplot2)

# ============================================================
# 1. READ DATA
# ============================================================

swot <- fread("/Users/rajani/Downloads/swot.csv")

open_loop <- fread(
  "/Users/rajani/Downloads/swot_assimilation_results/results_updated/experiment4_routed_discharge.csv"
)

# ============================================================
# 2. PREPARE SWOT DATA
# ============================================================

setnames(swot, "V1", "date")
swot[, date := as.IDate(date)]

swot_long <- melt(
  swot,
  id.vars = "date",
  variable.name = "station",
  value.name = "swot"
)

swot_long[, station := as.character(station)]

# ============================================================
# 3. PREPARE OPEN-LOOP DATA
# ============================================================

open_loop <- open_loop[
  date >= "2023-10-01" & date < "2024-10-01",
  .(
    date = as.IDate(date),
    station = as.character(gauge),
    open_loop = prior_cms
  )
]

# Check duplicate station-date records before merging
open_loop[, .N, by = .(date, station)][N > 1]

swot_long[, .N, by = .(date, station)][N > 1]

# ============================================================
# 4. MERGE DAILY DATA
# ============================================================

merge_data1 <- merge(
  swot_long,
  open_loop,
  by = c("date", "station"),
  all = FALSE
)

# Keep valid pairs
merge_data2 <- merge_data1[
  is.finite(swot) & is.finite(open_loop)
]

# ============================================================
# 5. CALCULATE DAILY DISCREPANCY
# ============================================================

merge_data2[, `:=`(
  diff = swot - open_loop,
  rel_diff = fifelse(
    open_loop != 0,
    (swot - open_loop) / open_loop,
    NA_real_
  )
)]

# Inspect the data
summary(merge_data2[, .(swot, open_loop, diff, rel_diff)])

# ============================================================
# 6. ASSIGN SEASONS
# ============================================================

merge_data2[, month := month(date)]

merge_data2[, season := fcase(
  month %in% c(12, 1, 2), "Winter",
  month %in% 3:5,         "Spring",
  month %in% 6:8,          "Summer",
  month %in% 9:11,         "Fall"
)]

merge_data2[, season := factor(
  season,
  levels = c("Winter", "Spring", "Summer", "Fall")
)]

# ============================================================
# 7. SUMMARISE BY STATION AND SEASON
# ============================================================

merge_data_seasonal <- merge_data2[
  ,
  .(
    mean_diff = mean(diff),
    mean_abs_diff = mean(abs(diff)),
    sd_diff = sd(diff),
    n_days = .N,
    positive_days = sum(diff > 0),
    negative_days = sum(diff < 0),
    positive_days_pct = 100 * mean(diff > 0),
    mean_reldiff = if (all(is.na(rel_diff))) {
      NA_real_
    } else {
      mean(rel_diff, na.rm = TRUE)
    }
  ),
  by = .(station, season)
]

# Inspect seasonal results
print(merge_data_seasonal)
summary(merge_data_seasonal)




ggplot(merge_data_seasonal, aes(x = mean_reldiff)) +
  geom_histogram(
    binwidth = 0.5,
    fill = "grey90",
    color = "black"
  ) +
  geom_vline(
    xintercept = 0,
    color = "red",
    linetype = "dashed",
    linewidth = 0.5
  ) +
  facet_wrap(~season) +
  coord_cartesian(xlim = c(-15, 15)) +
  labs(
    x = "Mean relative discharge difference",
    y = "Number of stations"
  ) +
  theme_minimal() +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 12)
  )

ggsave(
  "./output/updated/paper_fig/16g_histogram_relative_difference.png",
  width = 8,
  height = 5.5,
  units = "in",
  dpi = 600
)


library(data.table)

# Number of valid daily pairs by station and season
coverage <- merge_data2[
  ,
  .(
    n_days = uniqueN(date),
    first_date = min(date),
    last_date = max(date)
  ),
  by = .(station, season)
]

print(coverage[order(season, n_days)])

# Number of records per station and season
merge_data2[
  ,
  .(
    n_records = .N,
    n_unique_dates = uniqueN(date)
  ),
  by = .(station, season)
][n_records != n_unique_dates]



# Duplicate station-date combinations in SWOT
swot_long[
  ,
  .N,
  by = .(date, station)
][N > 1][order(-N)]

# Duplicate station-date combinations in open-loop
open_loop[
  ,
  .N,
  by = .(date, station)
][N > 1][order(-N)]




#################################################


library(data.table)
library(lubridate)
library(ggplot2)

# ============================================================
# 1. READ DATA
# ============================================================

swot <- fread("/Users/rajani/Downloads/swot.csv")

open_loop <- fread(
  "/Users/rajani/Downloads/swot_assimilation_results/results_updated/experiment4_routed_discharge.csv"
)

# ============================================================
# 2. PREPARE SWOT DATA (WIDE FORMAT)
# ============================================================

setnames(swot, "V1", "date")
swot[, date := as.IDate(date)]

# Standardise station column names
setnames(swot, setdiff(names(swot), "date"),
         as.character(setdiff(names(swot), "date")))

# ============================================================
# 3. PREPARE OPEN-LOOP DATA
# ============================================================

open_loop <- open_loop[
  date >= "2023-10-01" & date < "2024-10-01"
]

open_loop[, date := as.IDate(date)]
open_loop[, gauge := as.character(gauge)]

# Check duplicate date-gauge combinations
dup_open <- open_loop[
  ,
  .N,
  by = .(date, gauge)
][N > 1]

if (nrow(dup_open) > 0) {
  print(dup_open)
  stop("Duplicate date-gauge records found in open_loop. Resolve them before proceeding.")
}

# Keep only required columns
open_loop <- open_loop[
  ,
  .(date, station = gauge, open_loop = prior_cms)
]

# ============================================================
# 4. RESHAPE SWOT TEMPORARILY FOR MATCHING
# ============================================================

swot_long <- melt(
  swot,
  id.vars = "date",
  variable.name = "station",
  value.name = "swot",
  variable.factor = FALSE
)

swot_long[, station := as.character(station)]

# Check duplicate date-station combinations in SWOT
dup_swot <- swot_long[
  ,
  .N,
  by = .(date, station)
][N > 1]

if (nrow(dup_swot) > 0) {
  print(dup_swot)
  stop("Duplicate date-station records found in SWOT. Resolve them before proceeding.")
}

# ============================================================
# 5. MATCH SWOT AND OPEN-LOOP OBSERVATIONS
# ============================================================

# Use only dates and stations available in both datasets
merge_data2 <- merge(
  swot_long,
  open_loop,
  by = c("date", "station"),
  all = FALSE,
  allow.cartesian = FALSE
)

# Keep valid paired observations
merge_data2 <- merge_data2[
  is.finite(swot) & is.finite(open_loop)
]

# Check the number of matched observations
cat("Number of matched observations:", nrow(merge_data2), "\n")
cat("Number of stations:", uniqueN(merge_data2$station), "\n")
cat("Number of unique dates:", uniqueN(merge_data2$date), "\n")

# ============================================================
# 6. CALCULATE DISCHARGE DIFFERENCES
# ============================================================

merge_data2[
  ,
  `:=`(
    diff = swot - open_loop,
    rel_diff = fifelse(
      open_loop != 0,
      (swot - open_loop) / open_loop,
      NA_real_
    )
  )
]

# ============================================================
# 7. ASSIGN SEASONS
# ============================================================

merge_data2[, month := month(date)]

merge_data2[
  ,
  season := fcase(
    month %in% c(12, 1, 2), "Winter",
    month %in% 3:5,         "Spring",
    month %in% 6:8,         "Summer",
    month %in% 9:11,        "Fall"
  )
]

merge_data2[
  ,
  season := factor(
    season,
    levels = c("Winter", "Spring", "Summer", "Fall")
  )
]

# ============================================================
# 8. ANNUAL SUMMARY BY STATION
# ============================================================

merge_data_annual <- merge_data2[
  ,
  .(
    mean_diff = mean(diff),
    mean_abs_diff = mean(abs(diff)),
    sd_diff = sd(diff),
    n_obs = .N,
    positive_obs_pct = 100 * mean(diff > 0),
    mean_reldiff = if (all(is.na(rel_diff))) {
      NA_real_
    } else {
      mean(rel_diff, na.rm = TRUE)
    }
  ),
  by = station
]

# ============================================================
# 9. SEASONAL SUMMARY BY STATION
# ============================================================

merge_data_seasonal <- merge_data2[
  ,
  .(
    mean_diff = mean(diff),
    mean_abs_diff = mean(abs(diff)),
    sd_diff = sd(diff),
    n_obs = .N,
    positive_obs = sum(diff > 0),
    negative_obs = sum(diff < 0),
    zero_obs = sum(diff == 0),
    positive_obs_pct = 100 * mean(diff > 0),
    mean_reldiff = if (all(is.na(rel_diff))) {
      NA_real_
    } else {
      mean(rel_diff, na.rm = TRUE)
    }
  ),
  by = .(station, season)
]

print(merge_data_seasonal)
summary(merge_data_seasonal)

# ============================================================
# 10. COUNT STATIONS WITH POSITIVE / NEGATIVE DIFFERENCES
# ============================================================

station_changes <- merge_data_seasonal[
  ,
  .(
    positive = sum(mean_diff > 0),
    negative = sum(mean_diff < 0),
    zero = sum(mean_diff == 0),
    total = .N
  ),
  by = season
][
  ,
  `:=`(
    positive_pct = round(100 * positive / total, 1),
    negative_pct = round(100 * negative / total, 1)
  )
]

print(station_changes[order(season)])

# ============================================================
# 11. HISTOGRAM OF SEASONAL MEAN RELATIVE DIFFERENCES
# ============================================================

p <- ggplot(
  merge_data_seasonal,
  aes(x = mean_reldiff)
) +
  geom_histogram(
    binwidth = 0.5,
    fill = "grey90",
    color = "black"
  ) +
  geom_vline(
    xintercept = 0,
    color = "red",
    linetype = "dashed",
    linewidth = 0.5
  ) +
  facet_wrap(~season) +
  coord_cartesian(xlim = c(-15, 15)) +
  labs(
    x = "Mean relative discharge difference",
    y = "Number of stations"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10)
  )

print(p)

ggsave(
  "./output/updated/paper_fig/16g_histogram_relative_difference.png",
  plot = p,
  width = 8,
  height = 5.5,
  units = "in",
  dpi = 600
)

# ============================================================
# 12. SAVE OUTPUT TABLES
##############################################################



library(data.table)
library(ggplot2)
library(tidyr)
library(dplyr)
library(sf)
library(stringr)
library(hydroGOF)
library(reshape2)

# ==============================================================================
# 1. Paths & Configuration
# ==============================================================================
# Adjust input file paths as needed for your local environment
PATH_SWOT      <- "/Users/rajani/Downloads/swot.csv"
PATH_OPENLOOP  <- "/Users/rajani/Downloads/swot_assimilation_results/results_updated/experiment4_routed_discharge.csv"

# Add paths to open loop and assimilated runoff/baseflow outputs
PATH_RUNOFF_OL <- "/Users/rajani/Downloads/swot_assimilation_results/results_updated/experiment4_openloop_runoff.csv"
PATH_RUNOFF_DA <- "/Users/rajani/Downloads/swot_assimilation_results/results_updated/experiment4_assimilated_runoff.csv"
PATH_BASEFL_OL <- "/Users/rajani/Downloads/swot_assimilation_results/results_updated/experiment4_openloop_baseflow.csv"
PATH_BASEFL_DA <- "/Users/rajani/Downloads/swot_assimilation_results/results_updated/experiment4_assimilated_baseflow.csv"

# ==============================================================================
# 2. Load Datasets
# ==============================================================================
swot     <- fread(PATH_SWOT)
q_ol     <- fread(PATH_OPENLOOP)

roff_ol  <- fread(PATH_RUNOFF_OL)
roff_da  <- fread(PATH_RUNOFF_DA)
bflw_ol  <- fread(PATH_BASEFL_OL)
bflw_da  <- fread(PATH_BASEFL_DA)

# Filter date window
date_start <- "2023-10-01"
date_end   <- "2024-09-30"

# Helper function to melt/standardize tabular outputs
standardize_dt <- function(dt, val_name, date_col = "date", station_col = "gauge") {
  if (!"date" %in% names(dt)) setnames(dt, "V1", "date")
  if (is.element("gauge", names(dt))) setnames(dt, "gauge", "station")
  
  if (!"station" %in% names(dt)) {
    dt_long <- melt(dt, id.vars = "date", variable.name = "station", value.name = val_name)
  } else {
    dt_long <- dt[, .(date = as.IDate(date), station = as.character(station), value = get(val_name))]
    setnames(dt_long, "value", val_name)
  }
  dt_long[, date := as.IDate(date)]
  dt_long <- dt_long[date >= as.IDate(date_start) & date <= as.IDate(date_end)]
  return(dt_long)
}

# Standardize data tables
swot_long    <- standardize_dt(swot, "swot_q")
q_ol_long    <- standardize_dt(q_ol, "openloop_q")
roff_ol_long <- standardize_dt(roff_ol, "openloop_runoff")
roff_da_long <- standardize_dt(roff_da, "assimilated_runoff")
bflw_ol_long <- standardize_dt(bflw_ol, "openloop_baseflow")
bflw_da_long <- standardize_dt(bflw_da, "assimilated_baseflow")

# ==============================================================================
# 3. Data Merging & Feature Engineering
# ==============================================================================
# Merge Discharge, Runoff, and Baseflow into a unified Data Table
hyd_dt <- swot_long[q_ol_long, on = .(date, station)]
hyd_dt <- hyd_dt[roff_ol_long, on = .(date, station)]
hyd_dt <- hyd_dt[roff_da_long, on = .(date, station)]
hyd_dt <- hyd_dt[bflw_ol_long, on = .(date, station)]
hyd_dt <- hyd_dt[bflw_da_long, on = .(date, station)]

hyd_dt <- hyd_dt[complete.cases(hyd_dt), ]

# Compute differences (Assimilated - Open Loop)
hyd_dt[, `:=`(
  diff_q       = swot_q - openloop_q,
  rel_diff_q   = (swot_q - openloop_q) / (openloop_q + 1e-5),
  
  diff_roff    = assimilated_runoff - openloop_runoff,
  rel_diff_roff = (assimilated_runoff - openloop_runoff) / (openloop_runoff + 1e-5),
  
  diff_bflw    = assimilated_baseflow - openloop_baseflow,
  rel_diff_bflw = (assimilated_baseflow - openloop_baseflow) / (openloop_baseflow + 1e-5)
)]

# Assign seasons
hyd_dt[, month := month(date)]
hyd_dt[, season := fifelse(month %in% 3:5, "Spring",
                           fifelse(month %in% 6:8, "Summer",
                                   fifelse(month %in% 9:11, "Fall", "Winter")))]
hyd_dt[, season := factor(season, levels = c("Winter", "Spring", "Summer", "Fall"))]

# Aggregation by station and season
seasonal_summary <- hyd_dt[, .(
  mean_reldiff_q    = mean(rel_diff_q, na.rm = TRUE),
  mean_reldiff_roff = mean(rel_diff_roff, na.rm = TRUE),
  mean_reldiff_bflw = mean(rel_diff_bflw, na.rm = TRUE)
), by = .(station, season)]

# Melt summary to long-format for comparative plotting
seasonal_long <- melt(
  seasonal_summary, 
  id.vars = c("station", "season"),
  measure.vars = c("mean_reldiff_q", "mean_reldiff_roff", "mean_reldiff_bflw"),
  variable.name = "component", 
  value.name = "mean_reldiff"
)

# Rename component factor labels for plot clarity
seasonal_long[, component := factor(
  component, 
  levels = c("mean_reldiff_q", "mean_reldiff_roff", "mean_reldiff_bflw"),
  labels = c("Discharge (Q)", "Runoff (R)", "Baseflow (BF)")
)]

# ==============================================================================
# 4. Comparative Visualizations
# ==============================================================================

# Plot 1: Multi-component Relative Difference Histograms
p_hist <- ggplot(seasonal_long, aes(x = mean_reldiff, fill = component)) +
  geom_histogram(binwidth = 0.5, alpha = 0.7, color = "black", position = "identity") +
  geom_vline(xintercept = 0, color = "red", linetype = "dashed", linewidth = 0.5) + 
  facet_grid(season ~ component) + 
  coord_cartesian(xlim = c(-5, 5)) + 
  labs(
    x = "Relative Difference [(Assimilated - OpenLoop) / OpenLoop]",
    y = "Number of Stations",
    fill = "Hydrological Component"
  ) +
  theme_bw() +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "top",
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10)
  )

print(p_hist)

# Plot 2: Direct Scatter Comparison (Runoff/Baseflow updates vs Discharge updates)
p_scatter <- ggplot(seasonal_summary, aes(x = mean_reldiff_q)) +
  geom_point(aes(y = mean_reldiff_roff, color = "Runoff"), alpha = 0.6) +
  geom_point(aes(y = mean_reldiff_bflw, color = "Baseflow"), alpha = 0.6) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey40") +
  facet_wrap(~season) +
  coord_cartesian(xlim = c(-5, 5), ylim = c(-5, 5)) +
  labs(
    x = "Discharge Relative Difference",
    y = "Component Relative Difference",
    color = "Component"
  ) +
  theme_bw() +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "top"
  )

print(p_scatter)

# ==============================================================================
# 5. Export Output Plots
# ==============================================================================
dir.create("./output/updated/paper_fig", recursive = TRUE, showWarnings = FALSE)

ggsave("./output/updated/paper_fig/component_histogram_comparison.png",
       plot = p_hist, width = 9, height = 7, units = "in", dpi = 400)

ggsave("./output/updated/paper_fig/component_scatter_reflection.png",
       plot = p_scatter, width = 8, height = 6, units = "in", dpi = 400)


# ==============================================================================# ==============================================================================
# ==============================================================================# ==============================================================================

library(data.table)
library(ggplot2)
library(lubridate)

# -----------------------------------------------------------------------------
# 1. Read Updated Experiment Data
# -----------------------------------------------------------------------------
# Using experiment4_routed_discharge directly ensures 100% alignment with Fig 9
exp4 <- fread("/Users/rajani/Downloads/swot_assimilation_results/results_updated/experiment4_routed_discharge.csv")

# Filter to the active water year
exp4 <- exp4[date >= "2023-10-01" & date <= "2024-09-30"]

# -----------------------------------------------------------------------------
# 2. Compute Discharge Innovations / Updates
# -----------------------------------------------------------------------------
# Absolute difference in discharge (Posterior minus Prior in m3/s)
exp4[, diff_cms := posterior_cms - prior_cms]

# Assign standard meteorological seasonal tags (DJF, MAM, JJA, SON)
exp4[, month_num := month(date)]
exp4[, season := fifelse(month_num %in% c(12, 1, 2), "DJF",
                         fifelse(month_num %in% 3:5, "MAM",
                                 fifelse(month_num %in% 6:8, "JJA", "SON")))]

#exp4[, season := factor(season, levels = c("DJF", "MAM", "JJA", "SON"))]
exp4[, season := factor(season, 
                        levels = c("DJF", "MAM", "JJA", "SON"),
                        labels = c("Winter", "Spring", "Summer", "Fall"))]
# -----------------------------------------------------------------------------
# 3. Calculate Mean Difference per Station & Season
# -----------------------------------------------------------------------------
exp4_seasonal <- exp4[, .(mean_diff_cms = mean(diff_cms, na.rm = TRUE)), 
                      by = .(gauge, season)]

# -----------------------------------------------------------------------------
# 4. Plot Zero-Centered Histogram (Figure 8)
# -----------------------------------------------------------------------------
p_hist <- ggplot(exp4_seasonal, aes(x = mean_diff_cms)) +
  geom_histogram(binwidth = 10, fill = "grey90", color = "black") +
  geom_vline(xintercept = 0, color = "red", linetype = "dashed", linewidth = 0.6) + 
  facet_wrap(~season) + 
  labs(title = "Posterior_cms - Prior_cms",
    x = expression(Discharge~Difference~(m^3/s)),
    y = "Number of stations"
  ) +
  theme_bw(base_size = 14) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 12, face = "bold"),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10)
  )

print(p_hist)

# Save high-resolution figure
ggsave("/Users/rajani/Downloads/fig8_discharge_histogram_updated.png",
       plot = p_hist, width = 8, height = 5.5, units = "in", dpi = 600)




library(data.table)
library(ggplot2)

# -----------------------------------------------------------------------------
# 1. Calculate Seasonal Means per Gauge
# -----------------------------------------------------------------------------
exp4 <- fread("/Users/rajani/Downloads/swot_assimilation_results/results_updated/experiment4_routed_discharge.csv")
exp4 <- exp4[date >= "2023-10-01" & date <= "2024-09-30"]

exp4[, diff_cms := posterior_cms - prior_cms]
exp4[, month_num := month(date)]
exp4[, season := fifelse(month_num %in% c(12, 1, 2), "DJF",
                         fifelse(month_num %in% 3:5, "MAM",
                                 fifelse(month_num %in% 6:8, "JJA", "SON")))]
exp4[, season := factor(season, levels = c("DJF", "MAM", "JJA", "SON"))]

exp4_seasonal <- exp4[, .(mean_diff_cms = mean(diff_cms, na.rm = TRUE)), by = .(gauge, season)]

# -----------------------------------------------------------------------------
# 2. Publication-Quality Plot Construction
# -----------------------------------------------------------------------------
p_hist_pub <- ggplot(exp4_seasonal, aes(x = mean_diff_cms)) +
  # Draw zero reference line first so bars sit cleanly on top
  geom_vline(xintercept = 0, color = "#D55E00", linetype = "dashed", linewidth = 0.6) +
  geom_histogram(
    binwidth = 15, 
    fill = "grey85", 
    color = "black", 
    linewidth = 0.35,
    boundary = 0  # Align bin boundary exactly at zero
  ) +
  facet_wrap(~season, nrow = 2) +
  # Zoom into the meaningful station distribution without throwing away data
  coord_cartesian(xlim = c(-350, 50)) +
  scale_x_continuous(breaks = seq(-300, 50, by = 100)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    x = expression(Mean~Seasonal~Discharge~Update~~(m^3/s)),
    y = "Number of Stations"
  ) +
  theme_classic(base_size = 12) +
  theme(
    panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
    strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.5),
    strip.text = element_text(size = 11, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 10, color = "black"),
    axis.line = element_line(linewidth = 0.5)
  )

print(p_hist_pub)

# Save at exact publication dimensions
ggsave("./output/updated/paper_fig/Fig8_Discharge_Histograms_Pub.pdf",
       plot = p_hist_pub, width = 7, height = 5, units = "in")



# Calculate percentage update per gauge
exp4_seasonal_rel <- exp4[, .(
  pct_diff = mean((posterior_cms - prior_cms) / prior_cms * 100, na.rm = TRUE)
), by = .(gauge, season)]

p_hist_pct <- ggplot(exp4_seasonal_rel, aes(x = pct_diff)) +
  geom_vline(xintercept = 0, color = "#D55E00", linetype = "dashed", linewidth = 0.6) +
  geom_histogram(binwidth = 5, fill = "grey85", color = "black", linewidth = 0.35, boundary = 0) +
  facet_wrap(~season, nrow = 2) +
  coord_cartesian(xlim = c(-60, 20)) +
  labs(
    x = "Mean Seasonal Discharge Update (%)",
    y = "Number of Stations"
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.5),
    strip.text = element_text(size = 11, face = "bold"),
    axis.title = element_text(size = 12, face = "bold")
  )

p_hist_pct 



#############################

#SWOTQ-PRIOR Q FROM EXP4 PRIOR_CMS

library(data.table)
library(ggplot2)
library(lubridate)

# -----------------------------------------------------------------------------
# 1. Read SWOT Observations & Open-Loop / Prior Model Output
# -----------------------------------------------------------------------------
swot <- fread("/Users/rajani/Downloads/swot.csv")
exp4 <- fread("/Users/rajani/Downloads/swot_assimilation_results/results_updated/experiment4_routed_discharge.csv")

# Filter Prior data to active water year
exp4 <- exp4[date >= "2023-10-01" & date <= "2024-09-30"]

# -----------------------------------------------------------------------------
# 2. Reshape SWOT to Long Format & Merge
# -----------------------------------------------------------------------------
# Set date column if needed
if ("V1" %in% names(swot)) setnames(swot, "V1", "date")

swot_long <- melt(swot, id.vars = "date", variable.name = "gauge", value.name = "swot_cms")
swot_long[, date := as.IDate(date)]
swot_long[, gauge := as.character(gauge)]

# Clean missing values (-1e12 or NAs)
swot_long <- swot_long[!is.na(swot_cms) & swot_cms > -999]

# Merge SWOT with Model Prior
exp4[, gauge := as.character(gauge)]
exp4[, date := as.IDate(date)]

innov_dt <- merge(swot_long, exp4[, .(date, gauge, prior_cms)], by = c("date", "gauge"))

# -----------------------------------------------------------------------------
# 3. Calculate Innovations & Seasonal Groupings
# -----------------------------------------------------------------------------
# Innovation = SWOT minus Prior (m3/s)
innov_dt[, innov_cms := swot_cms - prior_cms]

# Assign seasonal tags (DJF, MAM, JJA, SON)
innov_dt[, month_num := month(date)]
innov_dt[, season := fifelse(month_num %in% c(12, 1, 2), "DJF",
                             fifelse(month_num %in% 3:5, "MAM",
                                     fifelse(month_num %in% 6:8, "JJA", "SON")))]

innov_dt[, season := factor(season, levels = c("DJF", "MAM", "JJA", "SON"))]

# Mean seasonal innovation per gauge station
innov_seasonal <- innov_dt[, .(mean_innov_cms = mean(innov_cms, na.rm = TRUE)), 
                           by = .(gauge, season)]

# -----------------------------------------------------------------------------
# 4. Publication-Standard Plot
# -----------------------------------------------------------------------------
p_innov_pub <- ggplot(innov_seasonal, aes(x = mean_innov_cms)) +
  geom_vline(xintercept = 0, color = "#D55E00", linetype = "dashed", linewidth = 0.6) +
  geom_histogram(
    binwidth = 15, 
    fill = "grey85", 
    color = "black", 
    linewidth = 0.35,
    boundary = 0
  ) +
  facet_wrap(~season, nrow = 2) +
  # Focus x-axis on main station cluster while preserving zero-line clarity
  coord_cartesian(xlim = c(-350, 50)) +
  scale_x_continuous(breaks = seq(-300, 50, by = 100)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    x = expression(Mean~Seasonal~Discharge~Innovation~~(SWOT - Prior)~~(m^3/s)),
    y = "Number of Stations"
  ) +
  theme_classic(base_size = 12) +
  theme(
    panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
    strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.5),
    strip.text = element_text(size = 11, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 10, color = "black"),
    axis.line = element_line(linewidth = 0.5)
  )

print(p_innov_pub)

# Save figure
ggsave("./output/updated/paper_fig/Fig8_Discharge_Innovations_SWOT_vs_Prior.pdf",
       plot = p_innov_pub, width = 7, height = 5, units = "in", dpi = 600)



# -----------------------------------------------------------------------------------------------
## Assimilated (Runoff+baseflow) - openloop (Runoff+baseflow)------------------------------------------



library(tidyverse)
library(lubridate)
library(data.table)
library(ggplot2)
library(viridis)
library(sf)

# -----------------------------------------------------------------------------
# 2. Read Both Experiments
# -----------------------------------------------------------------------------
# Replace with your actual directory paths
#data <- fread("/Users/rajani/Downloads/swot_assimilation_results/results_updated/fig9_runoff_baseflow_seasonal.csv")
data <- fread("./output/fig9_runoff_baseflow_seasonal.csv")
shapefile_path <- "./data/raw/ohio_basin/Ohio_basin.shp"
shapefile <- st_read(shapefile_path)

# -----------------------------------------------------------------------------
# 3. Plot 1: Domain-Averaged Time Series Line Plot
# -----------------------------------------------------------------------------

# Seasonal domain averages
season_avg <- data[, .(Open_Loop=mean(openloop_mm,na.rm=TRUE),
                       Assimilated=mean(assimilated_mm,na.rm=TRUE)), by=season]

# Long format for plotting
season_avg <- melt(season_avg,id.vars="season",variable.name="experiment",value.name="mean_runoff")
season_avg[, experiment := fifelse(experiment=="Open_Loop","Open Loop","Assimilated")]

# Set season order
season_avg[, season := factor(season,levels=c("DJF","MAM","JJA","SON"))]

# Plot
p_season <- ggplot(season_avg,aes(season,mean_runoff,color=experiment,group=experiment)) +
  geom_line(linewidth=0.8) + geom_point(size=2.5) +
  scale_color_manual(values=c("Open Loop"="#E69F00","Assimilated"="#0072B2")) +
  labs(title="Seasonal Domain-Averaged Total Runoff",
       x="Season",y="Total Runoff (mm)",color="Experiment") +
  theme_minimal(base_size=14) + theme(legend.position="bottom")

print(p_season)


# ---------------------------------------------------------
# 1. Seasonal domain averages
# ---------------------------------------------------------
season_avg <- data[, .(Open_Loop=mean(openloop_mm,na.rm=TRUE),
                       Assimilated=mean(assimilated_mm,na.rm=TRUE)),by=season]

season_avg <- melt(season_avg,id.vars="season",
                   variable.name="experiment",value.name="mean_runoff")

season_avg[,experiment:=fifelse(experiment=="Open_Loop","Open Loop","Assimilated")]
season_avg[,season:=factor(season,levels=c("DJF","MAM","JJA","SON"))]

p_season <- ggplot(season_avg,aes(season,mean_runoff,color=experiment,group=experiment))+
  geom_line(linewidth=.8)+geom_point(size=2.5)+
  scale_color_manual(values=c("Open Loop"="#E69F00","Assimilated"="#0072B2"))+
  labs(title="Seasonal Domain-Averaged Total Runoff",
       x="Season",y="Total Runoff (mm)",color="Experiment")+
  theme_minimal(base_size=14)+theme(legend.position="bottom")

print(p_season)


# ---------------------------------------------------------
# 2. Spatial mean runoff for each pixel
# ---------------------------------------------------------
spatial_avg <- melt(data[,.(lat,lon,
                            Open_Loop=openloop_mm,
                            Assimilated=assimilated_mm)],
                    id.vars=c("lat","lon"),
                    variable.name="experiment",
                    value.name="mean_runoff")

spatial_avg[,experiment:=fifelse(experiment=="Open_Loop",
                                 "Open Loop","Assimilated")]


# ---------------------------------------------------------
# 3. Side-by-side spatial maps
# ---------------------------------------------------------
p_spatial <- ggplot(spatial_avg,aes(lon,lat,fill=mean_runoff))+
  geom_tile()+
  facet_wrap(~experiment)+
  scale_fill_viridis_c(option="viridis",name="Runoff (mm)")+
  coord_quickmap()+
  labs(title="Mean Total Runoff Spatial Distribution",
       x="Longitude",y="Latitude")+
  theme_bw(base_size=14)

print(p_spatial)


summary(data[updated == "TRUE"])


ggplot(data[updated == "TRUE"],aes(lon,lat,fill=diff_mm))+ 
  #geom_tile() +
  geom_sf(data = shapefile , inherit.aes = FALSE, fill = NA, color = "black", size = 0.5) +
  geom_tile()+
  facet_wrap(~season)+
  scale_fill_gradient2(low="#B2182B",mid="white",high="#2166AC",
                       midpoint=0,name="Difference (mm)") + 
  coord_quickmap()+
  labs(title="Mean Total Runoff Spatial Distribution (Assimilation-Openloop)",
       x="Longitude",y="Latitude")+
  theme_bw(base_size=12)




# Save figure
ggsave("/Users/rajani/Downloads/Fig9_spatial_runoff_plot_assimlated_vs_openloop.pdf", width = 7, height = 5, units = "in", dpi = 600)