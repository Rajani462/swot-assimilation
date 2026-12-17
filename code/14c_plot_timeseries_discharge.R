# Generate Fig. 6 for the manuscript

library(data.table)
library(dplyr)
library(ggplot2)
library(hydroGOF)
library(reshape2)
library(tidyverse)
library(lubridate)

source('src/palettes.R')
source('src/graphics.R')
source('src/themes.R')
source('src/main.R')


# 1. Read the datasets ---------------------------------------------------
q_assim <- fread("./output/assimilated_q.csv")
swot <- fread("./data/preprocessed/swot.csv")
usgs <- fread("./data/preprocessed/usgs.csv")
open_loop <- fread("./output/openloop_q.csv")

# 2. Pre-process and merge datasets ---------------------------------------
setnames(q_assim, "V1", "date")
q_assim <- melt(q_assim, id.vars = "date", variable.name = "station", value.name = "discharge")

open_loop_long <- melt(open_loop, 
                       id.vars = "V1", 
                       variable.name = "station", 
                       value.name = "open_loop_discharge")
setnames(open_loop_long, "V1", "date")

merged_data <- merge(q_assim, open_loop_long, by = c("date", "station"), all = FALSE)

usgs_long <- melt(usgs, id.vars = "date", variable.name = "station", value.name = "usgs_discharge")
merged_full <- merge(merged_data, usgs_long, by = c("date", "station"), all.x = TRUE)

setnames(swot, old = names(swot)[1], new = "date")
swot_long <- melt(swot, id.vars = "date", variable.name = "station", value.name = "swot_discharge")

merged_full <- merge(merged_full, swot_long, by = c("date", "station"), all.x = TRUE)

setnames(merged_full, "discharge", "assim_discharge")
setDT(merged_full)
merged_full[usgs_discharge < 0, usgs_discharge := NA]
merged_full <- merged_full[complete.cases(usgs_discharge), ]

rmse <- function(predicted, observed) {
  valid_idx <- !is.na(predicted) & !is.na(observed)
  rmse_val <- sqrt(mean((predicted[valid_idx] - observed[valid_idx])^2))
  mean_obs <- mean(observed[valid_idx])
  rrmse_val <- (rmse_val / abs(mean_obs)) * 100
  return(rrmse_val)
}

# 3. Calculate metrics by station -----------------------------------------
metrics <- merged_full[!is.na(usgs_discharge), .(
  RMSE_assim = rmse(assim_discharge, usgs_discharge),
  RMSE_open = rmse(open_loop_discharge, usgs_discharge),
  NRMSE_assim = rmse(assim_discharge, usgs_discharge) / (mean(usgs_discharge, na.rm = TRUE)) * 100,
  NRMSE_open  = rmse(open_loop_discharge, usgs_discharge) / (mean(usgs_discharge, na.rm = TRUE)) * 100,
  NSE_assim = NSE(assim_discharge, usgs_discharge),
  NSE_open = NSE(open_loop_discharge, usgs_discharge),
  KGE_assim = notebook_kge(assim_discharge, usgs_discharge),
  KGE_open = notebook_kge(open_loop_discharge, usgs_discharge),
  Bias_assim = mean(assim_discharge - usgs_discharge, na.rm = TRUE),
  Bias_open = mean(open_loop_discharge - usgs_discharge, na.rm = TRUE),
  rBias_assim = mean(assim_discharge - usgs_discharge, na.rm = TRUE) / mean(usgs_discharge, na.rm = TRUE) * 100,
  rBias_open  = mean(open_loop_discharge - usgs_discharge, na.rm = TRUE) / mean(usgs_discharge, na.rm = TRUE) * 100
), by = station]

metrics[, `:=`(
  NSE_improvement  = round(NSE_assim - NSE_open, 2),
  KGE_improvement  = round(KGE_assim - KGE_open, 2),
  bias_improvement = round(abs(Bias_open) - abs(Bias_assim), 2),
  rmse_improvement = round(RMSE_open - RMSE_assim, 2)
)]

# 4. Select 1st and 3rd by KGE_assim for Best, 2 Least Changed, 2 Worst ---

best_improved  <- metrics[order(-KGE_assim)][c(1, 3)]
least_changed  <- metrics[order(abs(KGE_improvement))][1:2]
worst_improved <- metrics[order(KGE_improvement)][1:2]

best_improved[, improvement  := "1. Best Improvement"]
least_changed[, improvement  := "2. Least Changed"]
worst_improved[, improvement := "3. Worst Improvement"]

station_improvement_map <- rbindlist(list(best_improved, least_changed, worst_improved))
station_improvement_map <- unique(station_improvement_map, by = "station")
station_improvement_map[, improvement := factor(
  improvement,
  levels = c("1. Best Improvement", "2. Least Changed", "3. Worst Improvement")
)]

# 5. Merge selected stations back and construct clean strip labels --------
merged_selected <- merged_full[station %in% station_improvement_map$station]

setkey(station_improvement_map, station)
setkey(merged_selected, station)

merged_selected <- station_improvement_map[merged_selected]
merged_selected[, date := as.Date(date)]

plot_data <- melt(
  merged_selected,
  id.vars = c("date", "station", "improvement"),
  measure.vars = c("assim_discharge", "open_loop_discharge", "usgs_discharge", "swot_discharge"),
  variable.name = "type",
  value.name = "discharge"
)
setDT(plot_data)

# Strip out internal numeric prefixes for clean facet titles
plot_data[, clean_improvement := sub("^[0-9]\\.\\s*", "", improvement)]
plot_data[, panel_id := paste0(station, " (", clean_improvement, ")")]

station_order <- plot_data[!duplicated(panel_id), .(panel_id, improvement)]
setorder(station_order, improvement, panel_id)
plot_data[, panel_id := factor(panel_id, levels = station_order$panel_id)]

# 6. Format metrics text for the top-right corner of all panels ----------
stat_met3 <- metrics[station %in% station_improvement_map$station][, .(
  station, NSE_open, KGE_open, NSE_assim, KGE_assim, NSE_improvement, KGE_improvement
)]

panel_map <- unique(plot_data[, .(station, improvement, panel_id)])
stat_met3 <- merge(stat_met3, panel_map, by = "station", all.y = TRUE)

stat_met3[, lab := paste0(
  "Prior:  NSE = ", sprintf("%.2f", NSE_open),        " | KGE = ", sprintf("%.2f", KGE_open), "\n",
  "Post:   NSE = ", sprintf("%.2f", NSE_assim),       " | KGE = ", sprintf("%.2f", KGE_assim), "\n",
  "Change: NSE = ", sprintf("%.2f", NSE_improvement), " | KGE = ", sprintf("%.2f", KGE_improvement)
)]


metrics_pos <- plot_data[, .(
  label_x = max(date, na.rm = TRUE) - 5,        # try -10 to -25 days to nudge left
  label_y = max(discharge, na.rm = TRUE) * 0.96
), by = .(panel_id)]

stat_met3 <- merge(stat_met3, metrics_pos, by = "panel_id")

# 7. Create sequential panel letter tags ((a) to (f)) for top-left corner ----
unique_panels <- levels(plot_data$panel_id)
letter_tags   <- paste0("(", letters[seq_along(unique_panels)], ")")

panel_tag_data <- data.table(
  panel_id = factor(unique_panels, levels = unique_panels),
  tag = letter_tags
)

tag_pos <- plot_data[, .(
  tag_x = min(date, na.rm = TRUE),
  tag_y = max(discharge, na.rm = TRUE) * 0.99
), by = .(panel_id)]

panel_tag_data <- tag_pos[panel_tag_data, on = "panel_id"]

# 8. Generate Multi-panel Plot (2 columns x 3 rows) and Save --------------
p <- ggplot() +
  geom_line(data = plot_data[type != "swot_discharge"],
            aes(x = date, y = discharge, color = type), na.rm = TRUE) +
  geom_point(data = plot_data[type == "swot_discharge"],
             aes(x = date, y = discharge, color = type),
             shape = 16, size = 1.4, na.rm = TRUE) +
  facet_wrap(~ panel_id, scales = "free_y", ncol = 2) +
  labs(x = "Date", y = expression("Discharge (m"^3*"/s)"), color = "Discharge Type") +
  scale_color_manual(
    values = c(
      "assim_discharge"     = "#FF7F00",
      "open_loop_discharge" = "#3366CC",
      "usgs_discharge"      = "black",
      "swot_discharge"      = "red3"
    ),
    labels = c("Modified Assimilation", "Open-loop", "USGS", "SWOT")
  ) +
  scale_x_date(
    date_breaks = "2 months",
    date_labels = "%b %Y",
    expand = expansion(mult = c(0.01, 0.05))
  ) +
  # Metrics text anchored flush-right in the top-right corner for all panels
  geom_text(data = stat_met3,
            aes(x = label_x, y = label_y, label = lab),
            hjust = 1, vjust = 1, size = 2.8, parse = FALSE) +
  # Sequential panel letter tags ((a) to (f)) anchored flush-left in top-left
  geom_text(data = panel_tag_data,
            aes(x = tag_x, y = tag_y, label = tag),
            hjust = 0, vjust = 1, size = 3.0, fontface = "bold", parse = FALSE) +
  theme_matplotlib +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", size = 8.9),
    strip.background = element_rect(fill = "white"),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.key = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    legend.key.size = unit(0.9, "lines"),
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1, size = 8)
  )

print(p)

# Save the 6-panel summary figure
ggsave("./fig/14c_2col_timeseries_performance_grid.png", plot = p, width = 10.8, height = 8.5, dpi = 300)


########################################################