source('src/palettes.R')
source('src/graphics.R')
source('src/themes.R')

library(data.table)
library(dplyr)
library(ggplot2)
library(hydroGOF)
#library(egcm)
library(reshape2)

##################################

# Notebook-compatible KGE function (using relative variability / gamma component)
notebook_kge <- function(sim, obs) {
  valid <- !is.na(sim) & !is.na(obs)
  if (sum(valid) < 3) return(NA)
  
  s <- sim[valid]
  o <- obs[valid]
  
  if (mean(o) == 0 || sd(o) == 0 || sd(s) == 0) return(NA)
  
  r <- cor(s, o)
  beta <- mean(s) / mean(o)
  gamma <- (sd(s) / mean(s)) / (sd(o) / mean(o))
  
  kge_val <- 1.0 - sqrt((r - 1.0)^2 + (beta - 1.0)^2 + (gamma - 1.0)^2)
  return(kge_val)
}

# read the datasets -------------------------------------------------------

q_assim <- fread("./output/assimilated_q.csv")
swot <- fread("./data/preprocessed/swot.csv")
usgs <- fread("./data/preprocessed/usgs.csv")
open_loop <- fread("./output/openloop_q.csv")


# pre-process -------------------------------------------------------------

setnames(q_assim, "V1", "date")
q_assim <- melt(q_assim, id.vars = "date", variable.name = "station", value.name = "discharge")
open_loop_long <- melt(open_loop, 
                       id.vars = "V1", 
                       variable.name = "station", 
                       value.name = "open_loop_discharge")
unique(open_loop_long$station)

setnames(open_loop_long, "V1", "date")

merged_data <- merge(q_assim, open_loop_long, 
                     by = c("date", "station"), 
                     all = FALSE)

usgs_long <- melt(
  usgs,
  id.vars = "date",
  variable.name = "station",
  value.name = "usgs_discharge"
)

# Now merge with merged_data on date and station
merged_full <- merge(
  merged_data,
  usgs_long,
  by = c("date", "station"),
  all.x = TRUE
)

# Safely rename the first column of swot to 'date' regardless of its header name
setnames(swot, old = names(swot)[1], new = "date")

swot_long <- melt(
  swot,
  id.vars = "date",
  variable.name = "station",
  value.name = "swot_discharge"
)
swot_long <- melt(
  swot,
  id.vars = "date",
  variable.name = "station",
  value.name = "swot_discharge"
)

merged_full <- merge(
  merged_full,
  swot_long,
  by = c("date", "station"),
  all.x = TRUE
)

setnames(merged_full, "discharge", "assim_discharge")
setDT(merged_full)
summary(merged_full)
merged_full[usgs_discharge < 0, usgs_discharge := NA]
summary(merged_full)

merged_full <- merged_full[complete.cases(usgs_discharge), ]
rrmse <- function(predicted, observed) {
  valid_idx <- !is.na(predicted) & !is.na(observed)
  rmse_val <- sqrt(mean((predicted[valid_idx] - observed[valid_idx])^2))
  mean_obs <- mean(observed[valid_idx])
  rrmse_val <- (rmse_val / abs(mean_obs)) * 100
  return(rrmse_val)
}

merged_full[station == "CHARL"]
merged_full_long <- melt(merged_full, 
                         id.vars = c("date", "station"),
                         measure.vars = c("assim_discharge", "open_loop_discharge", "usgs_discharge", "swot_discharge"),
                         variable.name = "discharge_type", 
                         value.name = "discharge")

setDT(merged_full_long)

# Plot the time series
ggplot(merged_full_long[station == "CHARL"], aes(x = date, y = discharge, color = discharge_type)) +
  geom_line(na.rm = TRUE) +
  labs(title = "Discharge Time Series for CHARL Station",
       x = "Date", y = "Discharge (m³/s)", color = "Discharge Type") +
  theme_minimal()


metrics <- merged_full[!is.na(usgs_discharge), .(
  RMSE_assim = rmse(assim_discharge, usgs_discharge),
  RMSE_open = rmse(open_loop_discharge, usgs_discharge),
  
  # RRMSE
  NRMSE_assim = rmse(assim_discharge, usgs_discharge) / (mean(usgs_discharge, na.rm = TRUE)) * 100,
  NRMSE_open  = rmse(open_loop_discharge, usgs_discharge) / (mean(usgs_discharge, na.rm = TRUE)) * 100,
  
  # NSE and Notebook-Matched KGE
  NSE_assim = NSE(assim_discharge, usgs_discharge),
  NSE_open = NSE(open_loop_discharge, usgs_discharge),
  KGE_assim = notebook_kge(assim_discharge, usgs_discharge),
  KGE_open = notebook_kge(open_loop_discharge, usgs_discharge),
  
  # Bias (mean error)
  Bias_assim = mean(assim_discharge - usgs_discharge, na.rm = TRUE),
  Bias_open = mean(open_loop_discharge - usgs_discharge, na.rm = TRUE),
  
  # Relative Bias (percent)
  rBias_assim = mean(assim_discharge - usgs_discharge, na.rm = TRUE) / mean(usgs_discharge, na.rm = TRUE) * 100,
  rBias_open  = mean(open_loop_discharge - usgs_discharge, na.rm = TRUE) / mean(usgs_discharge, na.rm = TRUE) * 100
), by = station]

summary(metrics)

metrics[, `:=`(
  NSE_improvement  = round(NSE_assim - NSE_open, 2),
  KGE_improvement  = round(KGE_assim - KGE_open, 2),
  bias_improvement = round(abs(Bias_open) - abs(Bias_assim), 2),
  rmse_improvement = round(RMSE_open - RMSE_assim, 2)
)]

summary(metrics)

metrics[RMSE_assim < RMSE_open]
metrics[NSE_assim > NSE_open]
metrics[KGE_assim > KGE_open]
metrics[RMSE_assim < RMSE_open, station]

metrics[order(-KGE_improvement)] 
metrics[order(-NSE_improvement)] 

metrics_long <- melt(metrics, 
                     measure.vars = c("NSE_improvement", "KGE_improvement", "rmse_improvement", "bias_improvement"),
                     variable.name = "Metric", 
                     value.name = "Improvement")

levels(factor(metrics_long$Metric))
metrics_long$Metric <- factor(metrics_long$Metric,
                              levels = c("NSE_improvement", "KGE_improvement", "rmse_improvement", "bias_improvement"),
                              labels = c("NSE assimilation - NSE open-loop", "KGE assimilation - KGE open-loop", "RMSE open-loop - RMSE assimilation", "Bias open-loop - Bias assimilation"))

best_improved     <- metrics[order(-KGE_improvement)][1]  
metrics[order(-NSE_improvement)][1]

worst_improved    <- metrics[order(KGE_improvement)][1]   
metrics[order(NSE_improvement)][1]

least_changed     <- metrics[which.min(abs(KGE_improvement))]  
metrics[KGE_improvement == 0]
metrics[which.min(abs(NSE_improvement))]

list(
  Best_Improved = best_improved,
  Worst_Improved = worst_improved,
  Least_Changed = least_changed
)

best_improved[, improvement := "Best"]
worst_improved[, improvement := "Worst"]
least_changed[, improvement := "Least"]

station_improvement_map <- rbindlist(list(best_improved, worst_improved, least_changed))

merged_selected <- merged_full[station %in% station_improvement_map$station]

setkey(station_improvement_map, station)
setkey(merged_selected, station)

merged_selected <- station_improvement_map[merged_selected]
merged_selected[, date := as.Date(date)]

plot_data <- melt(merged_selected,
                  id.vars = c("date", "station", "improvement"),
                  measure.vars = c("assim_discharge", "open_loop_discharge", "usgs_discharge", "swot_discharge"),
                  variable.name = "type",
                  value.name = "discharge")

stat_met <- metrics[station %in% station_improvement_map$station]
stat_met2 <- stat_met[, .(station, NSE_improvement, KGE_improvement)]

stat_met2[plot_data, on = "station", improvement := i.improvement]

stat_met3 <- as_tibble(stat_met2) %>% 
  group_by(station) %>%
  mutate(lab = paste("NSE = ", NSE_improvement, "\nKGE = ", KGE_improvement))

setDT(plot_data)
setDT(stat_met3)

label_pos <- plot_data[, .(
  label_x = min(date, na.rm = TRUE) + 5,            
  label_y = max(discharge, na.rm = TRUE) * 0.99      
), by = .(station)]

stat_met3 <- label_pos[stat_met3, on = "station"]
stat_met3[, lab := paste0(
  'atop(Delta~NSE==', sprintf('%.3f', round(NSE_improvement, 3)),
  ', Delta~KGE==', sprintf('%.3f', round(KGE_improvement, 3)), ')'
)]

label_x <- max(plot_data$date, na.rm = TRUE)
facet_labels <- data.table(
  improvement = c("Best", "Least", "Worst"),
  station = c("Suter", "SARDI", "Josep"),
  label = c("a", "b", "c")
)

facet_labels <- merge(
  facet_labels,
  plot_data[, .(y = max(discharge, na.rm = TRUE)), by = .(improvement, station)],
  by = c("improvement", "station")
)[, x := label_x]  

ggplot() +
  geom_line(data = plot_data[type != "swot_discharge"], aes(x = date, y = discharge, color = type), na.rm = TRUE) +
  geom_point(data = plot_data[type == "swot_discharge"], aes(x = date, y = discharge, color = type),
             shape = 16, size = 1.6, na.rm = TRUE) + # Shape 15 = square marker matching Python style
  facet_wrap(~ improvement, scales = "free_y", nrow = 3) +  
  labs(x = "Date", y = expression("Discharge (m"^3*"/s)"), color = "Discharge Type") +
  scale_color_manual(values = c(
    "assim_discharge"     = "#FF7F00", # Matplotlib-style vibrant blue
    "open_loop_discharge" = "#3366CC",
    "usgs_discharge"      = "black",
    "swot_discharge"      = "red3"  # Matplotlib-style vivid orange
  ),
  labels = c("Assimilation", "Open-loop", "USGS", "SWOT")) +
  geom_label(data = stat_met3,
             aes(x = label_x, y = label_y, label = lab),
             label.padding = unit(0.1, "lines"),
             label.size = 0, size = 2.7,
             hjust = 0, vjust = 1, parse = TRUE) +  
  theme_matplotlib +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold"),
    strip.background = element_rect(fill = "white"),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.key = element_blank(),
    legend.title = element_blank(),
    axis.title.x = element_blank()
  ) +  
  geom_text(data = facet_labels,
            aes(x = x, y = y, label = label),
            hjust = 1.2, vjust = 1.2, fontface = "bold", size = 4)


# 1. Ensure your improvement variable has the correct factor order 
# (Replace with your actual panel category names in top-to-bottom order if needed)
# plot_data$improvement <- factor(plot_data$improvement, levels = c("Panel1", "Panel2", "Panel3"))

library(tidyverse)
library(lubridate)
library(data.table)
library(ggplot2)

# 1. Ensure improvement is a factor so facets maintain a predictable top-to-bottom order
plot_data$improvement <- factor(plot_data$improvement)

# 2. Automatically build facet_labels with safe coordinate estimates 
# (x = start of dates + offset, y = estimated high value for text placement)

facet_labels <- data.frame(
  improvement = levels(plot_data$improvement), 
  label = c("(a)", "(b)", "(c)"),
  x = min(plot_data$date, na.rm = TRUE) - 15, # Shifted slightly left of the axis start
  y = Inf                                    
)

# 3. Main Plot Code
ggplot() +
  geom_line(data = plot_data[type != "swot_discharge"], aes(x = date, y = discharge, color = type), na.rm = TRUE) +
  geom_point(data = plot_data[type == "swot_discharge"], aes(x = date, y = discharge, color = type),
             shape = 16, size = 1.6, na.rm = TRUE) + 
  facet_wrap(~ improvement, scales = "free_y", nrow = 3) +  
  labs(x = "Date", y = expression("Discharge (m"^3*"/s)"), color = "Discharge Type") +
  scale_color_manual(values = c(
    "assim_discharge"     = "#FF7F00", 
    "open_loop_discharge" = "#3366CC",
    "usgs_discharge"      = "black",
    "swot_discharge"      = "red3"  
  ),
  labels = c("Assimilation", "Open-loop", "USGS", "SWOT")) +
  geom_label(data = stat_met3,
             aes(x = label_x, y = label_y, label = lab),
             label.padding = unit(0.1, "lines"),
             label.size = 0, size = 2.7,
             hjust = 0, vjust = 1, parse = TRUE) +  
  theme_matplotlib +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold"),
    strip.background = element_rect(fill = "white"),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.key = element_blank(),
    legend.title = element_blank(),
    axis.title.x = element_blank()
  ) +  
  geom_text(data = facet_labels,
            aes(x = x, y = y, label = label),
            hjust = 0, vjust = 1.5, fontface = "bold", size = 4)

# 4. Save Figure
ggsave("./fig/14c_timeseries_assimilation_with_matrics.png",
       width = 7.0, height = 7.3, units = "in", dpi = 600)




worst_improved[, .(median_KGE_imp = median(KGE_improvement), median_NSE_imp = median(NSE_improvement))]
metrics[KGE_improvement < 0 | NSE_improvement < 0, .(station, KGE_improvement, NSE_improvement)]


# 1. KGE Degradation (Prior > Post / Improvement < 0)
kge_degraded <- metrics[KGE_improvement < 0]
cat("KGE Degraded Count:", nrow(kge_degraded), "\n")
print(kge_degraded[, .(station, KGE_improvement)])
cat("Median KGE Degradation:", median(kge_degraded$KGE_improvement), "\n\n")

# 2. NSE Degradation (Prior > Post / Improvement < 0)
nse_degraded <- metrics[NSE_assim < NSE_open]
cat("NSE Degraded Count:", nrow(nse_degraded), "\n")
print(nse_degraded[, .(station, NSE_improvement)])
cat("Median NSE Degradation:", median(nse_degraded$NSE_improvement), "\n")


# 1. Best Improved Statistics (e.g., top improvements based on KGE or NSE)
# Adjust the threshold (e.g., KGE_improvement > 0.2 or top N) depending on your criteria
best_improved_stats <- metrics[order(-KGE_improvement)][1:6] # or whatever subset/threshold you define
cat("Best Improved Count:", nrow(best_improved_stats), "\n")
print(best_improved_stats[, .(station, KGE_improvement, NSE_improvement, KGE_open, NSE_open)])
cat("Median Best Improvement - KGE:", median(best_improved_stats$KGE_improvement, best_improved_stats$KGE_open), "\n")
cat("Median Best Improvement - NSE:", median(best_improved_stats$NSE_improvement), "\n\n")

best_improved_stats[, .(median_KGE_imp = median(KGE_improvement), median_KGE_prio = median(KGE_open), median_NSE_prio = median(NSE_open))]


least_improved_stats <- metrics[order(KGE_improvement)][1:6]
least_improved_stats[, .(median_KGE_imp = median(KGE_improvement), median_KGE_prio = median(KGE_open), median_NSE_prio = median(NSE_open))]


worst_improved_NSE_stats <- metrics[NSE_assim < NSE_open]
worst_improved_NSE_stats[, .(median_KGE_imp = median(KGE_improvement), median_KGE_prio = median(KGE_open), median_NSE_prio = median(NSE_open))]


worst_improved_KGE_stats <- metrics[KGE_assim < KGE_open]
worst_improved_KGE_stats[, .(median_KGE_imp = median(KGE_improvement), median_KGE_prio = median(KGE_open), median_NSE_prio = median(NSE_open))]


# 2. Least Changed Statistics (e.g., absolute improvement close to 0, e.g., abs() < 0.02)
least_changed_stats <- metrics[abs(KGE_improvement) <= 0.02] # Adjust threshold as needed
cat("Least Changed Count:", nrow(least_changed_stats), "\n")
print(least_changed_stats[, .(station, KGE_improvement, NSE_improvement)])
cat("Median Least Changed - KGE:", median(least_changed_stats$KGE_improvement), "\n")
cat("Median Least Changed - NSE:", median(least_changed_stats$NSE_improvement), "\n")

######################################################################################################
#plot 2 from each categoery---------------------
######################################################################################################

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

##################################
# Notebook-compatible KGE function
##################################
notebook_kge <- function(sim, obs) {
  valid <- !is.na(sim) & !is.na(obs)
  if (sum(valid) < 3) return(NA)
  
  s <- sim[valid]
  o <- obs[valid]
  
  if (mean(o) == 0 || sd(o) == 0 || sd(s) == 0) return(NA)
  
  r <- cor(s, o)
  beta <- mean(s) / mean(o)
  gamma <- (sd(s) / mean(s)) / (sd(o) / mean(o))
  
  kge_val <- 1.0 - sqrt((r - 1.0)^2 + (beta - 1.0)^2 + (gamma - 1.0)^2)
  return(kge_val)
}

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

# 4. Select top 2 stations for Best, Least Changed, and Worst -------------
# best_improved  <- metrics[order(-KGE_improvement)][1:8]
best_improved <- metrics[order(-KGE_assim)][c(1, 3)]
least_changed  <- metrics[order(abs(KGE_improvement))][1:2]
worst_improved <- metrics[order(KGE_improvement)][1:2]


best_improved[, improvement := "1. Best Improvement"]
least_changed[, improvement := "2. Least Changed"]
worst_improved[, improvement := "3. Worst Improvement"]

station_improvement_map <- rbindlist(list(best_improved, least_changed, worst_improved))
station_improvement_map <- unique(station_improvement_map, by = "station")
station_improvement_map[, improvement := factor(improvement, levels = c("1. Best Improvement", "2. Least Changed", "3. Worst Improvement"))]

# 5. Merge selected stations back and construct clean strip labels --------
merged_selected <- merged_full[station %in% station_improvement_map$station]

setkey(station_improvement_map, station)
setkey(merged_selected, station)

merged_selected <- station_improvement_map[merged_selected]
merged_selected[, date := as.Date(date)]

plot_data <- melt(merged_selected,
                  id.vars = c("date", "station", "improvement"),
                  measure.vars = c("assim_discharge", "open_loop_discharge", "usgs_discharge", "swot_discharge"),
                  variable.name = "type",
                  value.name = "discharge")
setDT(plot_data)

# Strip out internal numeric prefixes for clean facet titles
plot_data[, clean_improvement := sub("^[0-9]\\.\\s*", "", improvement)]
plot_data[, panel_id := paste0(station, " (", clean_improvement, ")")]

station_order <- plot_data[!duplicated(panel_id), .(panel_id, improvement)]
setorder(station_order, improvement, panel_id)
plot_data[, panel_id := factor(panel_id, levels = station_order$panel_id)]

# 6. Format metrics text for the top-left corner --------------------------
stat_met3 <- metrics[station %in% station_improvement_map$station][, .(
  station, NSE_open, KGE_open, NSE_assim, KGE_assim, NSE_improvement, KGE_improvement
)]

panel_map <- unique(plot_data[, .(station, improvement, panel_id)])
stat_met3 <- merge(stat_met3, panel_map, by = "station", all.y = TRUE)

stat_met3[, lab := paste0(
  "Prior:  NSE = ", sprintf('%.2f', NSE_open),  " | KGE = ", sprintf('%.2f', KGE_open), "\n",
  "Post:   NSE = ", sprintf('%.2f', NSE_assim), " | KGE = ", sprintf('%.2f', KGE_assim), "\n",
  "Change: NSE = ", sprintf('%.2f', NSE_improvement), " | KGE = ", sprintf('%.2f', KGE_improvement)
)]

metrics_pos <- plot_data[, .(
  label_x = min(date, na.rm = TRUE),            
  label_y = max(discharge, na.rm = TRUE) * 0.99      
), by = .(panel_id)]

stat_met3 <- merge(stat_met3, metrics_pos, by = "panel_id")

# 7. Create sequential panel letter tags ((a) to (f)) for top-right corner ---
unique_panels <- levels(plot_data$panel_id)
letter_tags <- paste0("(", letters[1:length(unique_panels)], ")")

panel_tag_data <- data.table(
  panel_id = factor(unique_panels, levels = unique_panels),
  tag = letter_tags
)

tag_pos <- plot_data[, .(
  tag_x = max(date, na.rm = TRUE),
  tag_y = max(discharge, na.rm = TRUE) * 0.99
), by = .(panel_id)]

panel_tag_data <- tag_pos[panel_tag_data, on = "panel_id"]


# # Define the panels to remove
# panels_to_remove <- c("CHARL (Best Improvement)", "Josep (Best Improvement)")
# 
# # Filter out CHARL and Josep from both plotting and metrics datasets
# plot_data <- plot_data[!panel_id %in% panels_to_remove]
# stat_met3 <- stat_met3[!panel_id %in% panels_to_remove]
# 
# # Drop unused factor levels so only the 6 remaining panels are kept in order
# plot_data[, panel_id := droplevels(panel_id)]
# stat_met3[, panel_id := droplevels(panel_id)]
# 
# # Update unique_panels and regenerate sequential tags ((a) to (f))
# unique_panels <- levels(plot_data$panel_id)
# letter_tags   <- paste0("(", letters[seq_along(unique_panels)], ")")
# 
# # --- Your existing code continues below unchanged ---
# panel_tag_data <- data.table(
#   panel_id = factor(unique_panels, levels = unique_panels),
#   tag = letter_tags
# )
# 
# tag_pos <- plot_data[, .(
#   tag_x = max(date, na.rm = TRUE),
#   tag_y = max(discharge, na.rm = TRUE) * 0.99
# ), by = .(panel_id)]
# 
# panel_tag_data <- tag_pos[panel_tag_data, on = "panel_id"]
# 
# # 8. Generate Multi-panel Plot (2 columns x 3 rows) and Save --------------
# p <- ggplot() +
#   geom_line(data = plot_data[type != "swot_discharge"], aes(x = date, y = discharge, color = type), na.rm = TRUE) +
#   geom_point(data = plot_data[type == "swot_discharge"], aes(x = date, y = discharge, color = type),
#              shape = 16, size = 1.4, na.rm = TRUE) + 
#   facet_wrap(~ panel_id, scales = "free_y", ncol = 2) +  
#   labs(x = "Date", y = expression("Discharge (m"^3*"/s)"), color = "Discharge Type") +
#   scale_color_manual(values = c(
#     "assim_discharge"     = "#FF7F00", 
#     "open_loop_discharge" = "#3366CC",
#     "usgs_discharge"      = "black",
#     "swot_discharge"      = "red3"  
#   ),
#   labels = c("Modified Assimilation", "Open-loop", "USGS", "SWOT")) +
#   scale_x_date(
#     date_breaks = "2 months", 
#     date_labels = "%b %Y",
#     expand = expansion(mult = c(0.01, 0.05))
#   ) +
#   # Metrics text anchored flush-left in the top-left corner
#   geom_text(data = stat_met3,
#             aes(x = label_x, y = label_y, label = lab),
#             hjust = 0, vjust = 1, size = 2.8, parse = FALSE) +  
#   # Sequential panel letter tags ((a) to (f)) in the top-right corner
#   geom_text(data = panel_tag_data,
#             aes(x = tag_x, y = tag_y, label = tag),
#             hjust = 1, vjust = 1, size = 3.0, fontface = "bold", parse = FALSE) +
#   theme_matplotlib +
#   theme(
#     panel.background = element_rect(fill = "white", color = NA),
#     panel.grid.major = element_blank(),
#     panel.grid.minor = element_blank(),
#     strip.text = element_text(face = "bold", size = 8.9),
#     strip.background = element_rect(fill = "white"),
#     legend.position = "bottom",
#     legend.box = "vertical",
#     legend.key = element_blank(),
#     legend.title = element_blank(),
#     legend.text = element_text(size = 10),
#     legend.key.size = unit(0.9, "lines"),
#     axis.title.x = element_blank(),
#     axis.text.x = element_text(angle = 30, hjust = 1, size = 8)
#   )


# Select 2 Best Improvement (SMITH and OLD_S), 2 Least Changed, and 2 Worst Improvement
# best_improved  <- metrics[station %in% c("SMITH", "OLD_S")][order(-KGE_assim)][2:3]
# least_changed  <- metrics[order(abs(KGE_improvement))][1:2]
# worst_improved <- metrics[order(KGE_improvement)][1:2]
# 
# best_improved[, improvement  := "1. Best Improvement"]
# least_changed[, improvement  := "2. Least Changed"]
# worst_improved[, improvement := "3. Worst Improvement"]
# 
# station_improvement_map <- rbindlist(list(best_improved, least_changed, worst_improved))
# station_improvement_map <- unique(station_improvement_map, by = "station")
# station_improvement_map[, improvement := factor(
#   improvement,
#   levels = c("1. Best Improvement", "2. Least Changed", "3. Worst Improvement")
# )]
# 
# # 5. Merge selected stations back and construct clean strip labels --------
# merged_selected <- merged_full[station %in% station_improvement_map$station]
# 
# setkey(station_improvement_map, station)
# setkey(merged_selected, station)
# 
# merged_selected <- station_improvement_map[merged_selected]
# merged_selected[, date := as.Date(date)]
# 
# plot_data <- melt(
#   merged_selected,
#   id.vars = c("date", "station", "improvement"),
#   measure.vars = c("assim_discharge", "open_loop_discharge", "usgs_discharge", "swot_discharge"),
#   variable.name = "type",
#   value.name = "discharge"
# )
# setDT(plot_data)
# 
# # Strip out internal numeric prefixes for clean facet titles
# plot_data[, clean_improvement := sub("^[0-9]\\.\\s*", "", improvement)]
# plot_data[, panel_id := paste0(station, " (", clean_improvement, ")")]
# 
# station_order <- plot_data[!duplicated(panel_id), .(panel_id, improvement)]
# setorder(station_order, improvement, panel_id)
# plot_data[, panel_id := factor(panel_id, levels = station_order$panel_id)]
# 
# # 6. Format metrics text for the top-left corner --------------------------
# stat_met3 <- metrics[station %in% station_improvement_map$station][, .(
#   station, NSE_open, KGE_open, NSE_assim, KGE_assim, NSE_improvement, KGE_improvement
# )]
# 
# panel_map <- unique(plot_data[, .(station, improvement, panel_id)])
# stat_met3 <- merge(stat_met3, panel_map, by = "station", all.y = TRUE)
# 
# stat_met3[, lab := paste0(
#   "Prior:  NSE = ", sprintf("%.2f", NSE_open),        " | KGE = ", sprintf("%.2f", KGE_open), "\n",
#   "Post:   NSE = ", sprintf("%.2f", NSE_assim),       " | KGE = ", sprintf("%.2f", KGE_assim), "\n",
#   "Change: NSE = ", sprintf("%.2f", NSE_improvement), " | KGE = ", sprintf("%.2f", KGE_improvement)
# )]
# 
# metrics_pos <- plot_data[, .(
#   label_x = min(date, na.rm = TRUE),
#   label_y = max(discharge, na.rm = TRUE) * 0.99
# ), by = .(panel_id)]
# 
# stat_met3 <- merge(stat_met3, metrics_pos, by = "panel_id")
# 
# # 7. Create sequential panel letter tags ((a) to (f)) for top-right corner ---
# unique_panels <- levels(plot_data$panel_id)
# letter_tags   <- paste0("(", letters[seq_along(unique_panels)], ")")
# 
# panel_tag_data <- data.table(
#   panel_id = factor(unique_panels, levels = unique_panels),
#   tag = letter_tags
# )
# 
# tag_pos <- plot_data[, .(
#   tag_x = max(date, na.rm = TRUE),
#   tag_y = max(discharge, na.rm = TRUE) * 0.99
# ), by = .(panel_id)]
# 
# panel_tag_data <- tag_pos[panel_tag_data, on = "panel_id"]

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
  # Metrics text anchored flush-left in the top-left corner
  geom_text(data = stat_met3,
            aes(x = label_x, y = label_y, label = lab),
            hjust = 0, vjust = 1, size = 2.8, parse = FALSE) +
  # Sequential panel letter tags ((a) to (f)) in the top-right corner
  geom_text(data = panel_tag_data,
            aes(x = tag_x, y = tag_y, label = tag),
            hjust = 1, vjust = 1, size = 3.0, fontface = "bold", parse = FALSE) +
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

# metrics_pos <- plot_data[, .(
#   label_x = max(date, na.rm = TRUE),
#   label_y = max(discharge, na.rm = TRUE) * 0.96   # slightly higher than 0.90; try 0.98–1.00 if needed
# ), by = .(panel_id)]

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


# Save the publication-ready 6-panel summary figure
ggsave("./fig/6h_timeseries_performance_grid.png", plot = p, width = 7, height = 9, dpi = 300)

# Save the 6-panel summary figure
ggsave("./fig/supp_14c_2col_timeseries_performance_grid.png", plot = p, width = 10.8, height = 8.5, dpi = 300)









######################################################################################################
#plot 4 from each categoery---------------------
######################################################################################################

library(data.table)
library(dplyr)
library(ggplot2)
library(hydroGOF)
#library(egcm)
library(reshape2)
library(tidyverse)
library(lubridate)

source('src/palettes.R')
source('src/graphics.R')
source('src/themes.R')

##################################
# Notebook-compatible KGE function
##################################
notebook_kge <- function(sim, obs) {
  valid <- !is.na(sim) & !is.na(obs)
  if (sum(valid) < 3) return(NA)
  
  s <- sim[valid]
  o <- obs[valid]
  
  if (mean(o) == 0 || sd(o) == 0 || sd(s) == 0) return(NA)
  
  r <- cor(s, o)
  beta <- mean(s) / mean(o)
  gamma <- (sd(s) / mean(s)) / (sd(o) / mean(o))
  
  kge_val <- 1.0 - sqrt((r - 1.0)^2 + (beta - 1.0)^2 + (gamma - 1.0)^2)
  return(kge_val)
}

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


# 4. Select top 4 stations for Best, Least Changed, and Worst -------------
best_improved  <- metrics[order(-KGE_improvement)][1:4]
least_changed  <- metrics[order(abs(KGE_improvement))][1:4]
worst_improved <- metrics[order(KGE_improvement)][1:4]

best_improved[, improvement := "1. Best Improvement"]
least_changed[, improvement := "2. Least Changed"]
worst_improved[, improvement := "3. Worst Improvement"]

station_improvement_map <- rbindlist(list(best_improved, least_changed, worst_improved))
station_improvement_map <- unique(station_improvement_map, by = "station") # Prevent duplicate key joins
station_improvement_map[, improvement := factor(improvement, levels = c("1. Best Improvement", "2. Least Changed", "3. Worst Improvement"))]

# 5. Merge selected stations back to time-series data ---------------------
merged_selected <- merged_full[station %in% station_improvement_map$station]

setkey(station_improvement_map, station)
setkey(merged_selected, station)

merged_selected <- station_improvement_map[merged_selected]
merged_selected[, date := as.Date(date)]

plot_data <- melt(merged_selected,
                  id.vars = c("date", "station", "improvement"),
                  measure.vars = c("assim_discharge", "open_loop_discharge", "usgs_discharge", "swot_discharge"),
                  variable.name = "type",
                  value.name = "discharge")
setDT(plot_data)

# Create unique panel identifier and enforce strict row ordering
plot_data[, panel_id := paste0(station, " (", improvement, ")")]
station_order <- plot_data[!duplicated(panel_id), .(panel_id, improvement)]
setorder(station_order, improvement, panel_id)
plot_data[, panel_id := factor(panel_id, levels = station_order$panel_id)]

# 6. Format stats and label positions for the 12 panels -------------------
# stat_met2 <- metrics[station %in% station_improvement_map$station][, .(station, NSE_improvement, KGE_improvement)]
# stat_met2[plot_data, on = "station", improvement := i.improvement]
# 
# stat_met3 <- as_tibble(stat_met2) %>% 
#   group_by(station, improvement) %>%
#   mutate(lab = paste("NSE = ", NSE_improvement, "\nKGE = ", KGE_improvement),
#          panel_id = paste0(station, " (", improvement, ")"))
# 
# setDT(stat_met3)
# stat_met3[, panel_id := factor(panel_id, levels = levels(plot_data$panel_id))]
# 
# label_pos <- plot_data[, .(
#   label_x = min(date, na.rm = TRUE) + 5,            
#   label_y = max(discharge, na.rm = TRUE) * 0.99      
# ), by = .(panel_id)]
# 
# stat_met3 <- label_pos[stat_met3, on = "panel_id"]
# stat_met3[, lab := paste0(
#   'atop(Delta~NSE==', sprintf('%.3f', round(NSE_improvement, 3)),
#   ', Delta~KGE==', sprintf('%.3f', round(KGE_improvement, 3)), ')'
# )]

# 6. Format stats to include Open-Loop, Assimilated, and Delta cleanly
stat_met2 <- metrics[station %in% station_improvement_map$station][, .(
  station, NSE_open, KGE_open, NSE_assim, KGE_assim, NSE_improvement, KGE_improvement
)]
stat_met2[plot_data, on = "station", improvement := i.improvement]

stat_met3 <- as_tibble(stat_met2) %>% 
  group_by(station, improvement) %>%
  mutate(
    panel_id = paste0(station, " (", improvement, ")"),
    lab = paste0(
      "Open:  NSE = ", sprintf('%.2f', NSE_open), " | KGE = ", sprintf('%.2f', KGE_open), "\n",
      "Assim: NSE = ", sprintf('%.2f', NSE_assim), " | KGE = ", sprintf('%.2f', KGE_assim), "\n",
      "Delta: NSE = ", sprintf('%.2f', NSE_improvement), " | KGE = ", sprintf('%.2f', KGE_improvement)
    )
  )

setDT(stat_met3)
stat_met3[, panel_id := factor(panel_id, levels = levels(plot_data$panel_id))]

label_pos <- plot_data[, .(
  label_x = min(date, na.rm = TRUE) + 5,            
  label_y = max(discharge, na.rm = TRUE) * 0.99      
), by = .(panel_id)]

stat_met3 <- label_pos[stat_met3, on = "panel_id"]

# 7. Generate Multi-panel Plot (4 columns layout, strict row order) -------
# 7. Generate Multi-panel Plot with Cleaned and Tilted X-Axis Labels ---------
p <- ggplot() +
  geom_line(data = plot_data[type != "swot_discharge"], aes(x = date, y = discharge, color = type), na.rm = TRUE) +
  geom_point(data = plot_data[type == "swot_discharge"], aes(x = date, y = discharge, color = type),
             shape = 16, size = 1.4, na.rm = TRUE) + 
  facet_wrap(~ panel_id, scales = "free_y", ncol = 4) +  
  labs(x = "Date", y = expression("Discharge (m"^3*"/s)"), color = "Discharge Type") +
  scale_color_manual(values = c(
    "assim_discharge"       = "#FF7F00", 
    "open_loop_discharge" = "#3366CC",
    "usgs_discharge"       = "black",
    "swot_discharge"       = "red3"  
  ),
  labels = c("Assimilation", "Open-loop", "USGS", "SWOT")) +
  # Control date breaks and formatting cleanly
  scale_x_date(
    date_breaks = "4 months", 
    date_labels = "%b %Y"
  ) +
  geom_label(data = stat_met3,
             aes(x = label_x, y = label_y, label = lab),
             label.padding = unit(0.15, "lines"),
             label.size = 0, size = 2.2,
             hjust = 0, vjust = 1, parse = FALSE) +  # <--- Changed to parse = FALSE 
  theme_matplotlib +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", size = 8),
    strip.background = element_rect(fill = "white"),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.key = element_blank(),
    legend.title = element_blank(),
    axis.title.x = element_blank(),
    # Tilt x-axis text by 30 degrees and right-align to prevent overlap
    axis.text.x = element_text(angle = 30, hjust = 1, size = 8)
  )

print(p)

ggsave("./fig/supp_14c_timeseries_performance_grid.png", plot = p, width = 10, height = 8.5, dpi = 300)



########################################################


##############################################################################
# Skill change (DA - OL) as a function of baseline open-loop skill
# Adapted from the Yoon et al. (2026) Fig. S4 approach for the 54-station
# discharge assimilation. Run from the project root (same as your other scripts).
#
# Panels:
#  (a) station-level change vs baseline OL skill + running median
#  (b) assimilated vs open-loop skill with 1:1 line (avoids relying only on
#      delta-vs-baseline, which has a regression-to-the-mean artefact)
#  (c) distribution of change within baseline-skill groups (equal-count)
#  (d) % of stations improved / neutral / degraded within each group
##############################################################################

library(data.table)
library(ggplot2)
if (!requireNamespace("patchwork", quietly = TRUE)) install.packages("patchwork")
library(patchwork)

if (file.exists("src/themes.R")) {
  source("src/palettes.R"); source("src/graphics.R"); source("src/themes.R")
}
base_theme <- if (exists("theme_matplotlib")) theme_matplotlib else theme_bw()

# ---- 0. User settings -------------------------------------------------------
METRIC      <- "KGE"   # "KGE" or "NRMSE"
NEUTRAL_THR <- 0.001    # |change| <= thr is "neutral" (KGE units; use e.g. 5 for NRMSE, in % points)
N_GROUPS    <- 3       # equal-count groups of baseline skill (terciles); 54 stations is too few for 5 bins
YLIM        <- NULL    # e.g. c(-0.2, 0.6); NULL = automatic
OUT_FILE    <- "./fig/supp_skill_change_by_baseline.png"

# Updated colors: Removed Neutral
cols <- c(Degraded = "#FF7F00", Improved = "#3366CC")

# ---- 1. Metric functions (named differently from hydroGOF to avoid masking) --
kge_fun <- function(sim, obs) {
  valid <- !is.na(sim) & !is.na(obs)
  if (sum(valid) < 3) return(NA_real_)
  s <- sim[valid]; o <- obs[valid]
  if (mean(o) == 0 || sd(o) == 0 || sd(s) == 0) return(NA_real_)
  r     <- cor(s, o)
  beta  <- mean(s) / mean(o)
  gamma <- (sd(s) / mean(s)) / (sd(o) / mean(o))
  1 - sqrt((r - 1)^2 + (beta - 1)^2 + (gamma - 1)^2)
}
nrmse_fun <- function(sim, obs) {            # RMSE / mean(obs) * 100
  valid <- !is.na(sim) & !is.na(obs)
  sqrt(mean((sim[valid] - obs[valid])^2)) / mean(obs[valid]) * 100
}

# ---- 2. Read and merge (same logic as your scripts) -------------------------
q_assim   <- fread("./output/assimilated_q.csv")
open_loop <- fread("./output/openloop_q.csv")
usgs      <- fread("./data/preprocessed/usgs.csv")

setnames(q_assim,   "V1", "date")
setnames(open_loop, "V1", "date")

q_assim_l <- melt(q_assim,   id.vars = "date", variable.name = "station", value.name = "assim_discharge")
open_l    <- melt(open_loop, id.vars = "date", variable.name = "station", value.name = "open_loop_discharge")
usgs_l    <- melt(usgs,      id.vars = "date", variable.name = "station", value.name = "usgs_discharge")

dat <- merge(q_assim_l, open_l, by = c("date", "station"), all = FALSE)
dat <- merge(dat, usgs_l, by = c("date", "station"), all.x = TRUE)
dat[usgs_discharge < 0, usgs_discharge := NA]
dat <- dat[complete.cases(usgs_discharge)]

# ---- 3. Station metrics -----------------------------------------------------
metrics <- dat[, .(
  KGE_open    = kge_fun(open_loop_discharge, usgs_discharge),
  KGE_assim   = kge_fun(assim_discharge,     usgs_discharge),
  NRMSE_open  = nrmse_fun(open_loop_discharge, usgs_discharge),
  NRMSE_assim = nrmse_fun(assim_discharge,     usgs_discharge)
), by = station]

# delta > 0 always means "assimilation better"
if (METRIC == "KGE") {
  metrics[, `:=`(base = KGE_open, post = KGE_assim, delta = KGE_assim - KGE_open)]
  axis_lab <- "KGE"
} else {
  metrics[, `:=`(base = NRMSE_open, post = NRMSE_assim, delta = NRMSE_open - NRMSE_assim)]
  axis_lab <- "NRMSE (%)"
}
metrics <- metrics[is.finite(base) & is.finite(post)]

# ---- 4. Classes and baseline-skill groups -----------------------------------
metrics[, class := fcase(delta >  NEUTRAL_THR, "Improved",
                         delta < -NEUTRAL_THR, "Degraded",
                         default = "Neutral")]

# Keep only Degraded and Improved (remove Neutral)
metrics <- metrics[class != "Neutral"]

# Update factor levels (only Degraded and Improved)
metrics[, class := factor(class, levels = c("Degraded", "Improved"))]

brks <- unique(quantile(metrics$base, probs = seq(0, 1, length.out = N_GROUPS + 1), na.rm = TRUE))
metrics[, group := cut(base, breaks = brks, include.lowest = TRUE, dig.lab = 2)]
grp_tab <- metrics[, .N, by = group][order(group)]
grp_tab[, group_lab := sprintf("%s\n(n = %d)", group, N)]
metrics[grp_tab, on = "group", group_lab := i.group_lab]
metrics[, group_lab := factor(group_lab, levels = grp_tab$group_lab)]

# y-limits (clip extreme stations for readability, as in the reference figure)
if (is.null(YLIM)) {
  YLIM <- range(quantile(metrics$delta, c(0.03, 0.97)), -2 * NEUTRAL_THR, 2 * NEUTRAL_THR)
}

# ---- 5. Panels --------------------------------------------------------------
col_scale  <- scale_colour_manual(name = "Change", values = cols, drop = FALSE)
fill_scale <- scale_fill_manual(  name = "Change", values = cols, drop = FALSE)
thr_lines  <- geom_hline(yintercept = c(-NEUTRAL_THR, NEUTRAL_THR), linetype = "dashed", colour = "grey40")

# (a) distribution within groups (formerly c)
pa <- ggplot(metrics, aes(group_lab, delta)) +
  geom_hline(yintercept = 0, colour = "black") + thr_lines +
  geom_boxplot(outlier.shape = NA, fill = "grey85", colour = "grey30", width = 0.55) +
  geom_jitter(aes(colour = class), width = 0.12, size = 1.6, alpha = 0.85) +
  col_scale +
  coord_cartesian(ylim = YLIM) +
  labs(x = paste("Baseline open-loop", axis_lab, "group"),
       y = paste0("\u0394", axis_lab, " (DA \u2212 OL)")) +
  base_theme

# (b) share of improved / degraded (formerly d)
bars <- metrics[, .N, by = .(group_lab, class)][, pct := 100 * N / sum(N), by = group_lab]
pb <- ggplot(bars, aes(group_lab, pct, fill = class)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = ifelse(pct >= 5, sprintf("%.0f%%", pct), "")),
            position = position_stack(vjust = 0.5), colour = "white", size = 3.2, fontface = "bold") +
  fill_scale +
  labs(x = paste("Baseline open-loop", axis_lab, "group"), y = "Fraction of stations (%)") +
  base_theme

# Combine side-by-side and add tags
# Combine side-by-side and add tags
fig <- (pa | pb) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(
    legend.position = "bottom",
    # 1. Setting base_size forces everything to scale from the same starting point
    text = element_text(size = 12), 
    # 2. Explicitly control the text in both legends
    legend.text = element_text(size = 12),
    # 3. Make the symbols (dots/squares) slightly bigger to match the new text
    legend.key.size = unit(0.6, "cm"),
    # 4. Add a bit of spacing between the symbols and the text
    legend.spacing.x = unit(0.2, "cm")
  )

print(fig)
dir.create(dirname(OUT_FILE), showWarnings = FALSE, recursive = TRUE)
ggsave(OUT_FILE, fig, width = 10, height = 5.5, dpi = 300) 
# ---- 6. Numbers for the text -------------------------------------------------
cat("\nOverall (", METRIC, ", neutral threshold = ", NEUTRAL_THR, "):\n", sep = "")
print(metrics[, .(n = .N,
                  pct_improved_any  = round(100 * mean(delta > 0), 1),
                  pct_improved_thr  = round(100 * mean(class == "Improved"), 1),
                  pct_degraded_thr  = round(100 * mean(class == "Degraded"), 1),
                  median_delta      = round(median(delta), 3))])

cat("\nBy baseline-skill group:\n")
print(metrics[, .(n = .N,
                  median_base     = round(median(base), 3),
                  median_delta    = round(median(delta), 3),
                  pct_improved    = round(100 * mean(class == "Improved"), 1),
                  pct_degraded    = round(100 * mean(class == "Degraded"), 1)),
              by = group_lab][order(group_lab)])