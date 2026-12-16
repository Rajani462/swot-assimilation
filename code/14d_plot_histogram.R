library(data.table)
library(ggplot2)
library(tidyr)
library(dplyr)
library(patchwork)

source('src/palettes.R')
source('src/graphics.R')
source('src/themes.R')

library(hydroGOF)
#library(egcm)
library(reshape2)

###########################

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

# read data sets ----------------------------------------------------------

q_assim <- fread("./output/assimilated_q.csv")
swot <- fread("./data/preprocessed/swot.csv")
usgs <- fread("./data/preprocessed/usgs.csv")
open_loop <- fread("./output/openloop_q.csv")

#bas_run_assim <- fread("./output/runoff_assim_q_timeseries.csv")
bas_run_assim <- fread("./output/experiment4_routed_discharge.csv")
perfect_assim <- fread("./output/perfect_assimilated_q.csv")
naive_assim <- fread("./output/naive_assimilated_q.csv")

# pre_process and merge ---------------------------------------------------

q_assim[, name := factor("q_assim")]
perfect_assim[, name := factor("perfect_assim")]
naive_assim[, name := factor("naive_assim")]

assim_dat <- rbind(q_assim, perfect_assim, naive_assim)

setnames(assim_dat, "V1", "date")
assim_dat_long <- melt(assim_dat, id.vars = c("date", "name"), variable.name = "station", value.name = "discharge")
assim_dat_wide <- dcast(assim_dat_long, date + station ~ name, value.var = "discharge")
setDT(assim_dat_wide)

#bas_run_assim <- bas_run_assim[, .(date, station, br_assim = vic_dis_cms)]
bas_run_assim <- bas_run_assim[, .(date, station = gauge, br_assim = posterior_cms)]

assim_dat2 <- bas_run_assim[assim_dat_wide, on = .(date, station)]
unique(assim_dat2$station)

open_loop_long <- setDT(melt(open_loop, id.vars = "V1", variable.name = "station", value.name = "open_loop_discharge"))
unique(open_loop_long$station)
setnames(open_loop_long, "V1", "date")
assim_dat3 <- open_loop_long[assim_dat2, on = .(date, station)]

usgs_long <- setDT(melt(usgs, id.vars = "date", variable.name = "station", value.name = "usgs_discharge"))
assim_dat4 <- usgs_long[assim_dat3, on = .(date, station)]

# setnames(swot, "V1", "date")
swot_long <- setDT(melt(swot, id.vars = "date", variable.name = "station", value.name = "swot_discharge"))

merged_all <- swot_long[assim_dat4, on = .(date, station)]
setnames(merged_all, c("swot_discharge", "usgs_discharge", "open_loop_discharge"), 
         c("swot", "usgs", "open_loop"))

summary(merged_all)
merged_all[usgs < 0]
merged_all[usgs < 0, usgs := NA]
summary(merged_all)

unique(merged_all$station)

merged_all <- merged_all[complete.cases(usgs), ]
unique(merged_all$station)

# calculate the metrics for all stations ---------------------------------

model_vars <- c("naive_assim", "q_assim", "open_loop", "perfect_assim", "br_assim")

# Function to compute all metrics for one model using python/notebook-matched KGE
compute_metrics <- function(obs, sim) {
  list(
    RMSE  = rmse(sim, obs),
    NRMSE = rmse(sim, obs) / mean(obs, na.rm = TRUE) * 100,
    NSE   = NSE(sim, obs),
    KGE   = notebook_kge(sim, obs),
    Bias  = mean(sim - obs, na.rm = TRUE),
    rBias = mean(sim - obs, na.rm = TRUE) / mean(obs, na.rm = TRUE) * 100
  )
}

# Apply the function by station and model
metrics <- merged_all[, {
  obs <- usgs
  results <- lapply(model_vars, function(mod) {
    compute_metrics(obs, .SD[[mod]])
  })
  named_metrics <- setNames(unlist(results), paste0(rep(model_vars, each = length(results[[1]])), "_", names(results[[1]])))
  as.data.table(as.list(named_metrics))
}, by = station]

summary(metrics)

metrics[, `:=`(
  NSE_improvement   = round(perfect_assim_NSE - open_loop_NSE, 2),
  KGE_improvement   = round(perfect_assim_KGE - open_loop_KGE, 2),
  RBias_improvement = round(abs(open_loop_rBias) - abs(perfect_assim_Bias), 2),
  NRMSE_improvement = round(open_loop_NRMSE - perfect_assim_NRMSE, 2)
)]

summary(metrics)

metrics_long <- melt(metrics, 
                     measure.vars = c("NSE_improvement", "KGE_improvement", "NRMSE_improvement", "RBias_improvement"),
                     variable.name = "Metric", 
                     value.name = "Improvement")

levels(factor(metrics_long$Metric))
metrics_long$Metric <- factor(metrics_long$Metric,
                              levels = c("NSE_improvement", "KGE_improvement", "NRMSE_improvement", "RBias_improvement"),
                              labels = c("NSE assimilation - NSE open-loop", "KGE assimilation - KGE open-loop", "NRMSE open-loop - NRMSE assimilation", "RBias open-loop - RBias assimilation"))

# Split by metric for multi-panel plotting
metrics_split <- split(metrics_long, metrics_long$Metric)

ncol <- 2  
nrow <- ceiling(length(metrics_split) / ncol)

pct_metrics <- c("NRMSE open-loop - NRMSE assimilation", "RBias open-loop - RBias assimilation")

# plots <- lapply(seq_along(metrics_split), function(i) {
#   df <- metrics_split[[i]]
#   metric_name <- unique(df$Metric)
#   x <- df$Improvement
#   
#   q_lo <- quantile(x, 0.01, na.rm = TRUE)
#   q_hi <- quantile(x, 0.99, na.rm = TRUE)
#   pad  <- 0.1 * (q_hi - q_lo)
#   xlim_lo <- q_lo - pad
#   xlim_hi <- q_hi + pad
#   n_clipped <- sum(x < xlim_lo | x > xlim_hi, na.rm = TRUE)
#   
#   bw <- 2 * IQR(x, na.rm = TRUE) / length(x)^(1/3)
#   if (bw <= 0 || is.na(bw)) bw <- diff(range(x, na.rm = TRUE)) / 20
#   
#   med  <- median(x, na.rm = TRUE)
#   pct_improved <- mean(x > 0, na.rm = TRUE) * 100
#   n_val <- sum(!is.na(x))
#   unit <- if (metric_name %in% pct_metrics) "%" else ""
#   
#   row_idx <- ceiling(i / ncol)
#   col_idx <- ifelse(i %% ncol == 0, ncol, i %% ncol)
#   remove_x_title <- row_idx == 1
#   remove_y_title <- col_idx == ncol
#   
#   # label_txt <- sprintf("median = %.2f%s\n%.0f%% improved\nn = %d%s",
#   #                      med, unit, pct_improved, n_val,
#   #                      if (n_clipped > 0) sprintf("\n(%d beyond axis)", n_clipped) else "")
#   
#   ggplot(df, aes(x = Improvement)) + 
#     geom_histogram(breaks = bins, fill = BAR, color = "white", linewidth = 0.3) + 
#     # geom_histogram(binwidth = bw, fill = "grey80", color = "black", linewidth = 0.3,
#     #                boundary = 0) + 
#     geom_vline(xintercept = 0, linetype = "dashed", color = "red", linewidth = 0.4) +
#     coord_cartesian(xlim = c(xlim_lo, xlim_hi)) +
#     # annotate("text",
#     #          x = xlim_lo, y = Inf,
#     #          label = label_txt,
#     #          hjust = -0.05, vjust = 1.15, size = 2.6, lineheight = 0.9) +
#     labs(
#       title = metric_name,
#       x = if (remove_x_title) NULL else "Improvement",
#       y = if (remove_y_title) NULL else "Frequency"
#     ) +
#     # theme_small + 
#     theme_matplotlib + 
#     theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5))
# })
# 
# combined <- wrap_plots(plots, ncol = ncol)



plots <- lapply(seq_along(metrics_split), function(i) {
  df <- metrics_split[[i]]
  metric_name <- unique(df$Metric)
  x <- df$Improvement
  
  # Custom limits for each specific metric panel
  custom_lims <- c(3, 1.2, 50, 300) 
  lim_bound <- custom_lims[i]
  
  if (i == 2) {
    lim_bound <- max(abs(x), na.rm = TRUE) * 1.05 
  }
  
  # Decreased bin width: divide by 35 bins instead of 20 for finer resolution
  bw <- (2 * lim_bound) / 25 
  
  row_idx <- ceiling(i / ncol)
  col_idx <- ifelse(i %% ncol == 0, ncol, i %% ncol)
  remove_x_title <- row_idx == 1
  remove_y_title <- col_idx == ncol
  
  ggplot(df, aes(x = Improvement)) + 
    # geom_histogram(breaks = bw, fill = BAR, color = "white", linewidth = 0.3) +
    geom_histogram(binwidth = bw, fill = "grey", color = "white", linewidth = 0.3,
                   boundary = 0) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.4) +
    coord_cartesian(xlim = c(-lim_bound, lim_bound)) +
    labs(
      title = metric_name,
      x = if (remove_x_title) NULL else "Improvement",
      y = if (remove_y_title) NULL else "Frequency"
    ) +
    theme_matplotlib +  
    theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5))
})

combined <- wrap_plots(plots, ncol = ncol)

ggsave("./fig/14d_histogram_comparison_pre_post_assim_abs_zeor_centred.png",
       plot = combined, width = 7.2, height = 6, units = "in", dpi = 600)




# Modified LETKF vs naive LETKF -------------------------------------------

merged_all_filtered <- merged_all[, .(date, station, swot, usgs, open_loop, q_assim, perfect_assim, naive_assim)]

plot_data_letkf <- setDT(melt(merged_all_filtered,
                              id.vars = c("date", "station"),
                              measure.vars = c("naive_assim", "q_assim", "open_loop", "usgs", "swot"),
                              variable.name = "type",
                              value.name = "discharge"))


ggplot() + 
  geom_line(data = plot_data_letkf[station == "PERU" & type != "swot"], 
            aes(x = date, y = discharge, color = type, linetype = type), na.rm = TRUE) +
  geom_point(data = plot_data_letkf[station == "PERU" & type == "swot"], 
             aes(x = date, y = discharge, color = type),
             shape = 16, size = 1.5, na.rm = TRUE) +
  labs(x = "Date", y = expression("Discharge (m"^3*"/s)")) + 
  scale_color_manual(
    name = "Discharge Type",
    values = c(
      "naive_assim" = "ivory4",
      "q_assim"     = "#FF7F00",
      "open_loop"   = "#3366CC",
      "usgs"        = "black",
      "swot"        = "red3"
    ), 
    labels = c("Naive assimilation", "Modified assimilation", "Open-loop", "USGS", "SWOT"),
    guide = guide_legend(override.aes = list(shape = c(NA, NA, NA, NA, 16), linetype = c("solid", "solid", "solid", "solid", "blank")))
  ) +
  scale_linetype_manual(
    name = "Discharge Type",
    values = c(
      "naive_assim" = "solid",
      "q_assim"     = "solid",
      "open_loop"   = "solid",
      "usgs"        = "solid", 
      "swot"        = "blank"
    ), 
    labels = c("Naive assimilation", "Modified assimilation", "Open-loop", "USGS", "SWOT"),
    guide = "none"
  ) +
  theme_matplotlib + 
  theme(
    legend.title = element_blank(), 
    legend.position = c(0.12, 0.84),
    legend.direction = "vertical",  
    legend.box = "vertical",
    legend.background = element_blank(),      
    legend.box.background = element_blank(),  
    legend.key = element_blank(),
    panel.grid.major = element_blank(), # Removes major grid lines
    panel.grid.minor = element_blank(), # Removes minor grid lines
    axis.title.x = element_blank()
  )

ggsave("./fig/14d_timeseries_naive_LETKF_modf_LETKF_PERU.png",
       width = 7, height = 6, units = "in", dpi = 600)


################################################################################
#Old codes-------------

library(data.table)

# Ensure data.table format
setDT(plot_data_letkf)

# 1. Extract SWOT and USGS data specifically for the station "PERU"
peru_dt = plot_data_letkf[station == "PERU" & type %in% c("swot", "usgs")]

# If your SWOT and USGS values are in separate rows by date, cast/merge them:
peru_wide = dcast(peru_dt, date ~ type, value.var = "discharge")

setDT(peru_wide)
# 2. Compute Relative Bias (rBias in %)
# Standard formulation: 100 * sum(swot - usgs) / sum(usgs)  (or average percentage bias)
peru_wide[, diff := swot - usgs]

# Remove rows with NAs (e.g., missing SWOT passes or missing USGS records)
peru_clean = na.omit(peru_wide, cols = c("swot", "usgs"))

# Calculate percentage relative bias (rBias)
rbias_peru = 100 * sum(peru_clean$swot - peru_clean$usgs) / sum(peru_clean$usgs)
cat(sprintf("SWOT Relative Bias at PERU: %.2f%%\n", rbias_peru))






library(data.table)

# 1. Ensure plot_data_letkf is a data.table
setDT(plot_data_letkf)

# 2. Reshape data from long to wide format for 'swot' and 'usgs' types
swot_vs_usgs <- dcast(
  plot_data_letkf[type %in% c("swot", "usgs")], 
  date + station ~ type, 
  value.var = "discharge"
)

# 3. Filter out missing pass days (where swot or usgs is NA) 
swot_vs_usgs_clean <- na.omit(swot_vs_usgs, cols = c("swot", "usgs"))

# Ensure the cleaned subset is explicitly a data.table before grouping
setDT(swot_vs_usgs_clean)

# 4. Calculate per-station metrics (Number of passes, Mean USGS, Mean SWOT, and rBias %)
swot_rbias_by_station <- swot_vs_usgs_clean[, .(
  n_passes   = .N,
  mean_usgs  = mean(usgs),
  mean_swot  = mean(swot),
  swot_rBias = 100 * (sum(swot - usgs) / sum(usgs))
), by = station][order(-abs(swot_rBias))] # Sort by largest absolute bias

# -------------------------------------------------------------
# 5. Display Station Results
# -------------------------------------------------------------
print(swot_rbias_by_station)

# Extract specific station (e.g., "PERU")
peru_metrics <- swot_rbias_by_station[station == "PERU"]
cat("\n--- SWOT Bias Metrics for PERU ---\n")
print(peru_metrics)

# -------------------------------------------------------------
# 6. Summary Statistics Across All Stations
# -------------------------------------------------------------
overall_swot_bias_summary <- swot_rbias_by_station[, .(
  total_gauges = .N,
  median_rBias = median(swot_rBias),
  mean_rBias   = mean(swot_rBias),
  iqr_rBias    = IQR(swot_rBias),
  min_rBias    = min(swot_rBias),
  max_rBias    = max(swot_rBias)
)]

cat("\n--- Summary Statistics Across All Gauges ---\n")
print(overall_swot_bias_summary)

metrics[station == "PERU"]
# -------------------------------------------------------------
# Export Results to CSV (Optional)
# -------------------------------------------------------------
# fwrite(swot_rbias_by_station, "/Users/rajani/R_projects/swot_assimlation/data/supplement/swot_vs_usgs_rbias_all_stations.csv")






library(data.table)
library(ggplot2)
library(tidyr)
library(dplyr)
library(patchwork)
#install.packages("patchwork")

setwd('/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation')

source('src/palettes.R')
source('src/graphics.R')
source('src/themes.R')

library(hydroGOF)
library(egcm)
library(reshape2)

###########################

# read data sets ----------------------------------------------------------

# q_assim <- fread("/project/pi_kandread_umass_edu/swot-assimilation/output/q_assimilated_final.csv")
# perfect_assim <- fread("/project/pi_kandread_umass_edu/swot-assimilation/output/q_assimilated_perfect.csv")
# naive_assim <- fread("/project/pi_kandread_umass_edu/swot-assimilation/output/q_assimilated_naive.csv")

# bas_run_assim <- fread("/project/pi_kandread_umass_edu/swot-assimilation/output/assimilation/both/rout/disc_timeseries.csv")

# open_loop <- fread("/project/pi_kandread_umass_edu/swot-assimilation/output/q_openloop.csv")
# swot <- fread("/project/pi_kandread_umass_edu/swot-assimilation/data/swot.csv")
# usgs <- fread("/project/pi_kandread_umass_edu/swot-assimilation/data/usgs.csv")

q_assim <- fread("/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation/output/updated/assimilated_q.csv")
swot <- fread("/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation/output/swot.csv")
usgs <- fread("/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation/output/usgs.csv")
open_loop <- fread("/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation/output/updated/openloop_q.csv")

bas_run_assim <- fread("/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation/output/updated/runoff_assim_q_timeseries.csv")
perfect_assim <- fread("/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation/output/updated/perfect_assimilated_q.csv")
naive_assim <- fread("/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation/output/updated/naive_assimilated_q.csv")

# pre_process and merge ---------------------------------------------------

q_assim[, name := factor("q_assim")]
perfect_assim[, name := factor("perfect_assim")]
naive_assim[, name := factor("naive_assim")]

assim_dat <- rbind(q_assim, perfect_assim, naive_assim)

setnames(assim_dat, "V1", "date")
assim_dat_long <- melt(assim_dat, id.vars = c("date", "name"), variable.name = "station", value.name = "discharge")
assim_dat_wide <- dcast(assim_dat_long, date + station ~ name, value.var = "discharge")
setDT(assim_dat_wide)

bas_run_assim <- bas_run_assim[, .(date, station, br_assim = vic_dis_cms)]

assim_dat2 <- bas_run_assim[assim_dat_wide, on = .(date, station)]
unique(assim_dat2$station)

open_loop_long <- setDT(melt(open_loop, id.vars = "V1", variable.name = "station", value.name = "open_loop_discharge"))
unique(open_loop_long$station)
setnames(open_loop_long, "V1", "date")
assim_dat3 <- open_loop_long[assim_dat2, on = .(date, station)]

usgs_long <- setDT(melt(usgs, id.vars = "date", variable.name = "station", value.name = "usgs_discharge"))
assim_dat4 <- usgs_long[assim_dat3, on = .(date, station)]


setnames(swot, "V1", "date")
swot_long <- setDT(melt(swot, id.vars = "date", variable.name = "station", value.name = "swot_discharge"))

merged_all <- swot_long[assim_dat4, on = .(date, station)]
setnames(merged_all, c("swot_discharge", "usgs_discharge", "open_loop_discharge"), 
         c("swot", "usgs", "open_loop"))


summary(merged_all)
merged_all[usgs < 0]
merged_all[usgs < 0, usgs := NA]
summary(merged_all)

unique(merged_all$station)

merged_all <- merged_all[complete.cases(usgs), ]
unique(merged_all$station)


# calculate the metrics for all 54 stations -------------------------------

model_vars <- c("naive_assim", "q_assim", "open_loop", "perfect_assim", "br_assim")

# Function to compute all metrics for one model
compute_metrics <- function(obs, sim) {
  list(
    RMSE  = rmse(sim, obs),
    NRMSE = rmse(sim, obs) / mean(obs, na.rm = TRUE) * 100,
    NSE   = NSE(sim, obs),
    KGE   = KGE(sim, obs, method = "2012"),
    Bias  = mean(sim - obs, na.rm = TRUE),
    rBias = mean(sim - obs, na.rm = TRUE) / mean(obs, na.rm = TRUE) * 100
  )
}

# Apply the function by station and model
metrics <- merged_all[, {
  obs <- usgs
  # Compute metrics for each model
  results <- lapply(model_vars, function(mod) {
    compute_metrics(obs, .SD[[mod]])
  })
  # Create a named list of metrics
  named_metrics <- setNames(unlist(results), paste0(rep(model_vars, each = length(results[[1]])), "_", names(results[[1]])))
  # Return as a one-row data.table using transpose
  as.data.table(as.list(named_metrics))
}, by = station]

summary(metrics)

metrics[, `:=`(
  NSE_improvement  = round(perfect_assim_NSE - open_loop_NSE, 2),
  KGE_improvement  = round(perfect_assim_KGE - open_loop_KGE, 2),
  RBias_improvement = round(abs(open_loop_rBias) - abs(perfect_assim_Bias), 2),
  NRMSE_improvement = round(open_loop_NRMSE - perfect_assim_NRMSE, 2)
)]

summary(metrics)

metrics[q_assim_NSE > open_loop_NSE, station]#45/54 stations improved 46
metrics[q_assim_KGE > open_loop_KGE, station]#50/54 stations improved

metrics[q_assim_NRMSE < open_loop_NRMSE, station]#43/54 stations improved
metrics[q_assim_rBias < open_loop_rBias, station]#50/54 stations improved

metrics[perfect_assim_NRMSE > open_loop_NRMSE, station]
metrics[perfect_assim_rBias > open_loop_rBias, station]
metrics[perfect_assim_KGE < open_loop_KGE, station]
metrics[perfect_assim_NSE < open_loop_NSE, station]

decl_KGE_perfect <- metrics[perfect_assim_KGE < open_loop_KGE]
round(median(decl_KGE_perfect$perfect_assim_KGE), 2)

median(metrics$perfect_assim_KGE)
median(metrics$perfect_assim_NSE)
median(metrics$perfect_assim_NRMSE)
median(metrics$perfect_assim_rBias)

median(metrics$q_assim_NRMSE)
median(metrics$q_assim_rBias)

decl_KGE <- metrics[q_assim_KGE < open_loop_KGE]
summary(decl_KGE)

round(median(decl_KGE$q_assim_KGE), 2)
round(median(decl_KGE$open_loop_KGE), 2)


decl_NRMSE <- metrics[q_assim_NRMSE > open_loop_NRMSE]
round(median(decl_NRMSE$q_assim_NRMSE), 2)
round(median(decl_NRMSE$open_loop_NRMSE), 2)

round(median(decl_KGE$q_assim_KGE) - median(decl_KGE$open_loop_KGE), 2)

metrics_long <- melt(metrics, 
                     measure.vars = c("NSE_improvement", "KGE_improvement", "NRMSE_improvement", "RBias_improvement"),
                     variable.name = "Metric", 
                     value.name = "Improvement")

# Rename the Metric values for clearer facet labels
levels(factor(metrics_long$Metric))
metrics_long$Metric <- factor(metrics_long$Metric,
                              levels = c("NSE_improvement", "KGE_improvement", "NRMSE_improvement", "RBias_improvement"),
                              labels = c("NSE assimilation - NSE open-loop", "KGE assimilation - KGE open-loop", "NRMSE open-loop - NRMSE assimilation", "RBias open-loop - RBias assimilation"))


# Plot
# ggplot(metrics_long, aes(x = reorder(station, -Improvement), y = Improvement)) +
#   geom_bar(stat = "identity", fill = "steelblue") +
#   facet_wrap(~ Metric, scales = "free_x") +
#   coord_flip() +
#   labs(x = "Station", y = "") +
#   theme_small + 
#   theme(
#     axis.text.y = element_text(size = 3)
#   )
# 
# 
# ggsave("./fig/14d_barplot_comparison_pre_post_perfect_assim_abs.png",
#        width = 10.2, height = 5.3, units = "in", dpi = 600)


# # Step 1: compute max absolute Improvement per Metric
# limits_df <- metrics_long %>%
#   group_by(Metric) %>%
#   summarize(max_abs = max(abs(Improvement), na.rm = TRUE)) %>%
#   mutate(xmin = -max_abs, xmax = max_abs)
# 
# # Step 2: merge limits back into original data
# metrics_long_scaled <- metrics_long %>%
#   left_join(limits_df, by = "Metric")
# 
# # Step 3: plot with custom limits using stat = "identity" in geom_histogram
# ggplot(metrics_long_scaled, aes(x = Improvement)) +
#   geom_histogram(bins = 20, fill = "steelblue", color = "black") +
#   geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
#   facet_wrap(~ Metric, scales = "free") +
#   labs(x = "Improvement", y = "Frequency of stations") +
#   theme_minimal() +
#   coord_cartesian(xlim = c(-1, 1))  # This won't vary per facet, unfortunately


# plots <- metrics_long %>%
#   split(.$Metric) %>%
#   lapply(function(df) {
#     max_val <- max(abs(df$Improvement), na.rm = TRUE)
#     ggplot(df, aes(x = Improvement)) +
#       geom_histogram(bins = 25, fill = "grey", color = "black") +
#       geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
#       coord_cartesian(xlim = c(-max_val, max_val)) +
#       labs(title = unique(df$Metric), x = "Improvement", y = "Frequency") + 
#       theme_small + 
#       theme(plot.title = element_text(face = "bold", size = 8, hjust = 0.5))
#     
#   })


# Split by metric
metrics_split <- split(metrics_long, metrics_long$Metric)

ncol <- 2  # number of columns in the grid
nrow <- ceiling(length(metrics_split) / ncol)

plots <- lapply(seq_along(metrics_split), function(i) {
  df <- metrics_split[[i]]
  max_val <- max(abs(df$Improvement), na.rm = TRUE)
  
  # Row and column indices (1-based)
  row_idx <- ceiling(i / ncol)
  col_idx <- ifelse(i %% ncol == 0, ncol, i %% ncol)
  
  # Conditions
  remove_x_title <- row_idx == 1
  remove_y_title <- col_idx == ncol
  
  ggplot(df, aes(x = Improvement)) +
    geom_histogram(bins = 25, fill = "grey", color = "black") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red", size = 0.3) +
    coord_cartesian(xlim = c(-max_val, max_val)) +
    labs(
      title = unique(df$Metric),
      x = if (remove_x_title) NULL else "Improvement",
      y = if (remove_y_title) NULL else "Frequency"
    ) +
    theme_small + 
    theme(plot.title = element_text(face = "bold", size = 8, hjust = 0.5))
    # theme(
    #   plot.title = element_text(face = "bold", size = 14, hjust = 0.5)
    # )
})

plots
# Combine in a 2-column grid
wrap_plots(plots, ncol = 2)

ggsave("./output/updated/paper_fig/14d_histogram_comparison_pre_post_assim_abs_zeor_centred.png",
       width = 7.2, height = 5.3, units = "in", dpi = 600)



library(ggplot2)
library(patchwork)
library(dplyr)

# Metrics where values are in percent — adjust names to match your actual df$Metric labels
pct_metrics <- c("NRMSE open-loop - NRMSE assimilation", "RBias open-loop - RBias assimilation")

plots <- lapply(seq_along(metrics_split), function(i) {
  df <- metrics_split[[i]]
  metric_name <- unique(df$Metric)
  x <- df$Improvement
  
  # --- Outlier-aware x-limits: clip to 1st-99th percentile with padding,
  # instead of full min/max, so 1-2 extreme points don't flatten the panel
  q_lo <- quantile(x, 0.01, na.rm = TRUE)
  q_hi <- quantile(x, 0.99, na.rm = TRUE)
  pad  <- 0.1 * (q_hi - q_lo)
  xlim_lo <- q_lo - pad
  xlim_hi <- q_hi + pad
  n_clipped <- sum(x < xlim_lo | x > xlim_hi, na.rm = TRUE)
  
  # Freedman–Diaconis bin width, computed on the FULL data (not clipped)
  # so bar widths stay consistent even though we zoom the view
  bw <- 2 * IQR(x, na.rm = TRUE) / length(x)^(1/3)
  if (bw <= 0 || is.na(bw)) bw <- diff(range(x, na.rm = TRUE)) / 20
  
  med  <- median(x, na.rm = TRUE)
  pct_improved <- mean(x > 0, na.rm = TRUE) * 100
  n_val <- sum(!is.na(x))
  unit <- if (metric_name %in% pct_metrics) "%" else ""
  
  row_idx <- ceiling(i / ncol)
  col_idx <- ifelse(i %% ncol == 0, ncol, i %% ncol)
  remove_x_title <- row_idx == 1
  remove_y_title <- col_idx == ncol
  
  label_txt <- sprintf("median = %.2f%s\n%.0f%% improved\nn = %d%s",
                        med, unit, pct_improved, n_val,
                        if (n_clipped > 0) sprintf("\n(%d beyond axis)", n_clipped) else "")
  
  ggplot(df, aes(x = Improvement)) +
    geom_histogram(breaks = bins, fill = BAR, color = "white", linewidth = 0.3) +
    # geom_histogram(binwidth = bw, fill = "grey80", color = "black", linewidth = 0.3,
    #                 boundary = 0) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red", linewidth = 0.4) +
    coord_cartesian(xlim = c(xlim_lo, xlim_hi)) +
    annotate("text",
             x = xlim_lo, y = Inf,
             label = label_txt,
             hjust = -0.05, vjust = 1.15, size = 2.6, lineheight = 0.9) +
    labs(
      title = metric_name,
      x = if (remove_x_title) NULL else "Improvement (assimilation benefit)",
      y = if (remove_y_title) NULL else "Frequency"
    ) +
    theme_small +
    theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5))
})

combined <- wrap_plots(plots, ncol = ncol) +
  plot_annotation(
    tag_levels = "a",
    caption = "Positive values indicate improvement from data assimilation relative to open-loop.\nDashed red line = zero (no change). Axes clipped to 1st-99th percentile; extreme values noted in-panel. n = number of basins/events per panel.",
    theme = theme(plot.caption = element_text(size = 7, hjust = 0))
  )

combined
                       
#ggsave("assimilation_improvement.png", combined, width = 7, height = 6, dpi = 400)
    
# Modified LETKF vs naive LETKF -------------------------------------------

mergded_all_filterd <- merged_all[, .(date, station, swot, usgs, open_loop, q_assim, perfect_assim, naive_assim)]
# Melt the data to long format for easier plotting of multiple lines
plot_data_letkf <- setDT(melt(mergded_all_filterd,
                              id.vars = c("date", "station"),
                              measure.vars = c("naive_assim", "q_assim", "open_loop", "usgs", "swot"),
                              variable.name = "type",
                              value.name = "discharge"))

## Plot 
ggplot() + 
  geom_line(data = plot_data_letkf[station == "PERU" & type != "swot"], aes(x = date, y = discharge, color = type), na.rm = TRUE) +
  geom_point(data = plot_data_letkf[station == "PERU" & type == "swot"], aes(x = date, y = discharge, color = type),
             shape = 16, size = 1, na.rm = TRUE) +
  geom_line(na.rm = TRUE) +
  #facet_grid(improvement~station, scales = "free_y") + 
  #facet_wrap(~ improvement + station, scales = "free_y", nrow = 3) + 
  labs(x = "Date", y = expression("Discharge (m"^3*"/s)"),
       color = "Discharge Type") + 
  scale_color_manual(values = c(
    "naive_assim" = "steelblue",
    "q_assim" = "orange",
    "open_loop" = "ivory4",
    "usgs" = "black",
    "swot" = "red3"
  ), labels = c("Naive assimilation", "Modified assimilation", "Open-loop", "USGS", "SWOT")) +
  theme_small + 
  theme(legend.title = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank()
        )

ggsave("./output/updated/paper_fig/14d_timeseries_naive_LETKF_modf_LETKF_PERU.png",
       width = 7.1, height = 5.3, units = "in", dpi = 600)







###############################################################################

plots <- lapply(seq_along(metrics_split), function(i) {
  df <- metrics_split[[i]]
  max_val <- max(abs(df$Improvement), na.rm = TRUE)
  
  # Row and column indices (1-based)
  row_idx <- ceiling(i / ncol)
  col_idx <- ifelse(i %% ncol == 0, ncol, i %% ncol)
  
  # Conditions
  remove_x_title <- row_idx == 1
  remove_y_title <- col_idx == ncol
  
  p <- ggplot(df, aes(x = Improvement)) +
    geom_histogram(bins = 25, fill = "grey", color = "black") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red", size = 0.3) +
    labs(
      title = unique(df$Metric),
      x = if (remove_x_title) NULL else "Improvement",
      y = if (remove_y_title) NULL else "Frequency"
    ) +
    theme_small + 
    theme(plot.title = element_text(face = "bold", size = 8, hjust = 0.5))
  
  # Apply fixed x-axis limits only for the 4th plot
  if (i == 4) {
    p <- p + coord_cartesian(xlim = c(-200, 200))
  } else {
    p <- p + coord_cartesian(xlim = c(-max_val, max_val))
  }
  
  return(p)
})

#increase the number of bins for
plots <- lapply(seq_along(metrics_split), function(i) {
  df <- metrics_split[[i]]
  max_val <- max(abs(df$Improvement), na.rm = TRUE)
  
  # Row and column indices (1-based)
  row_idx <- ceiling(i / ncol)
  col_idx <- ifelse(i %% ncol == 0, ncol, i %% ncol)
  
  # Conditions
  remove_x_title <- row_idx == 1
  remove_y_title <- col_idx == ncol
  
  # Histogram layer: adjust bins for the 4th plot
  hist_layer <- if (i == 4) {
    geom_histogram(bins = 50, fill = "grey", color = "black")  # Increased bin count
  } else {
    geom_histogram(bins = 25, fill = "grey", color = "black")
  }
  
  # Create the plot
  p <- ggplot(df, aes(x = Improvement)) +
    hist_layer +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red", size = 0.3) +
    labs(
      title = unique(df$Metric),
      x = if (remove_x_title) NULL else "Improvement",
      y = if (remove_y_title) NULL else "Frequency"
    ) +
    theme_small + 
    theme(plot.title = element_text(face = "bold", size = 8, hjust = 0.5))
  
  # Apply fixed xlim only for the 4th plot
  p <- p + coord_cartesian(xlim = if (i == 4) c(-100, 100) else c(-max_val, max_val))
  
  return(p)
})











# # Sort and extract the top 2 stations for each category
# best_improved     <- metrics[order(-KGE_improvement)][1:2]  # Get top 2 best improved
# worst_improved    <- metrics[order(total_improvement)][1:2]   # Get top 2 worst improved
# least_changed     <- metrics[order(abs(total_improvement))][1:2]  # Get top 2 least changed

# Sort and extract the top 2 stations for each category
best_improved     <- metrics[order(-KGE_improvement)][1]  # Get top 1 best improved
metrics[order(-NSE_improvement)][1]

worst_improved    <- metrics[order(KGE_improvement)][1]   # Get top 1 worst improved
metrics[order(NSE_improvement)][1]

least_changed     <- metrics[which.min(abs(KGE_improvement))]  # Get top 2 least changed
metrics[which.min(abs(NSE_improvement))]

# Show results
list(
  Best_Improved = best_improved,
  Worst_Improved = worst_improved,
  Least_Changed = least_changed
)

# Extract the station names for the top 2 stations from each category
# best_stations   <- best_improved$station
# worst_stations  <- worst_improved$station
# least_stations  <- least_changed$station
# 
# # Display the station names
# list(
#   Best_Improved_Stations = best_stations,
#   Worst_Improved_Stations = worst_stations,
#   Least_Changed_Stations = least_stations
# )
# 
# 
# 
# # Filter all datasets
# # Collect all three target stations into a vector
# selected_stations <- c(best_stations, worst_stations, least_stations)
# 
# # Filter the merged_full time series
# merged_selected <- merged_full[station %in% selected_stations]
# 
# # Define the mapping between station and improvement label
# improvement_labels <- c(
#   "STONE" = "Best",
#   "CHARL" = "Best",
#   "ASHLA" = "Least",
#   "PETER" = "Least",
#   "Josep" = "Worst",
#   "Comme" = "Worst"
# )

# Assume these are already data.tables with a 'station' column
best_improved[, improvement := "Best"]
worst_improved[, improvement := "Worst"]
least_changed[, improvement := "Least"]

# Combine them
station_improvement_map <- rbindlist(list(best_improved, worst_improved, least_changed))

# Filter merged_full
merged_selected <- merged_all[station %in% station_improvement_map$station]

# Join to add 'improvement' labels
setkey(station_improvement_map, station)
setkey(merged_selected, station)

merged_selected <- station_improvement_map[merged_selected]



# Add the new column based on station name
#merged_selected[, improvement := improvement_labels[as.character(station)]]

merged_selected[, date := as.Date(date)]

# Melt the data to long format for easier plotting of multiple lines
plot_data <- melt(merged_selected,
                  id.vars = c("date", "station", "improvement"),
                  measure.vars = c("q_assim", "open_loop", "usgs", "swot"),
                  variable.name = "type",
                  value.name = "discharge")

# Plot
ggplot(plot_data, aes(x = date, y = discharge, color = type)) +
  geom_line(na.rm = TRUE) +
  #facet_grid(improvement~station, scales = "free_y") + 
  facet_wrap(~ improvement + station, scales = "free_y", nrow = 3) + 
  labs(title = "Discharge Time Series by Station",
       x = "Date", y = "Discharge (units)",
       color = "Discharge Type") +
  theme_minimal() +
  theme(strip.text = element_text(face = "bold"),
        legend.position = "bottom")


library(dplyr)
stat_met <- metrics[station %in% station_improvement_map$station]
stat_met2 <- stat_met[, .(station, NSE_improvement, KGE_improvement)]

stat_met2[plot_data, on = "station", improvement := i.improvement]

stat_met3 <- as_tibble(stat_met2) %>% group_by(improvement) %>%
  group_by(station) %>%
  mutate(lab = paste("NSE = ", NSE_improvement, "\nKGE = ", KGE_improvement))

#plot

# Ensure data.tables
setDT(plot_data)
setDT(stat_met3)

# Step 1: Compute label position per station
label_pos <- plot_data[, .(
  label_x = min(date, na.rm = TRUE) + 5,            # a few days in from left edge
  label_y = max(discharge, na.rm = TRUE) * 0.99      # near top of y-scale
), by = .(station)]

# Step 2: Join these positions into stat_met3
stat_met3 <- label_pos[stat_met3, on = "station"]
stat_met3[, lab := sprintf("NSE = %.3f\nKGE = %.3f", NSE_improvement, KGE_improvement)]

ggplot() +
  geom_line(data = plot_data[type != "swot"], aes(x = date, y = discharge, color = type), na.rm = TRUE) +
  geom_point(data = plot_data[type == "swot"], aes(x = date, y = discharge, color = type),
             shape = 16, size = 1, na.rm = TRUE) +
  facet_wrap(~ improvement + station, scales = "free_y", nrow = 3) +
  labs(x = "Date", y = "Discharge (cms)", color = "Discharge Type") +
  scale_color_manual(values = c(
    "q_assim" = "steelblue",
    "open_loop" = "ivory4",
    "usgs" = "black",
    "swot" = "red3"
  ),
  labels = c("Assimilation", "Open-loop", "USGS", "SWOT")) +
  geom_label(data = stat_met3,
             aes(x = label_x, y = label_y, label = lab),
             label.padding = unit(0.1, "lines"),
             label.size = 0, size = 2.5,
             hjust = 0, vjust = 1) +
  theme_small +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold"),
    #strip.text = element_blank(), to remove the titles
    strip.background = element_rect(fill = "white"),
    legend.position = "right",
    legend.box = "vertical",
    legend.key = element_blank(),
    legend.title = element_blank(),
    axis.title.x = element_blank()
  )

ggsave("./paper_fig/14d_timeseries_assimilation3_with_matrics.png",
       width = 10.2, height = 5.3, units = "in", dpi = 600)

# ggsave("./paper_fig/14c_timeseries_assimilation6_with_matrics.png",
#        width = 10.2, height = 5.3, units = "in", dpi = 600)



# Modified LETKF vs naive LETKF -------------------------------------------

mergded_all_filterd <- merged_all[, .(date, station, swot, usgs, open_loop, q_assim, perfect_assim, naive_assim)]
# Melt the data to long format for easier plotting of multiple lines
plot_data_letkf <- setDT(melt(mergded_all_filterd,
                  id.vars = c("date", "station"),
                  measure.vars = c("naive_assim", "q_assim", "open_loop", "usgs", "swot"),
                  variable.name = "type",
                  value.name = "discharge"))

## Plot 
ggplot() + 
  geom_line(data = plot_data_letkf[station == "Suter" & type != "swot"], aes(x = date, y = discharge, color = type), na.rm = TRUE) +
  geom_point(data = plot_data_letkf[station == "Suter" & type == "swot"], aes(x = date, y = discharge, color = type),
             shape = 16, size = 1, na.rm = TRUE) +
  geom_line(na.rm = TRUE) +
  #facet_grid(improvement~station, scales = "free_y") + 
  #facet_wrap(~ improvement + station, scales = "free_y", nrow = 3) + 
  labs(x = "Date", y = "Discharge (units)",
       color = "Discharge Type") + 
  scale_color_manual(values = c(
    "naive_assim" = "orange",
    "q_assim" = "steelblue",
    "open_loop" = "ivory4",
    "usgs" = "black",
    "swot" = "red3"
  ), labels = c("Naive_assimilation", "Modified_assimilation", "Open-loop", "USGS", "SWOT")) +
  theme_small + 
  theme(legend.title = element_blank(), legend.position = "bottom")

ggsave("./fig/14d_timeseries_naive_LETKF_modf_LETKF.png",
       width = 10.2, height = 5.3, units = "in", dpi = 600)


ggplot() + 
  geom_line(data = plot_data_letkf[station == "PERU" & type != "swot"], aes(x = date, y = discharge, color = type), na.rm = TRUE) +
  geom_point(data = plot_data_letkf[station == "PERU" & type == "swot"], aes(x = date, y = discharge, color = type),
             shape = 16, size = 1, na.rm = TRUE) +
  geom_line(na.rm = TRUE) +
  #facet_grid(improvement~station, scales = "free_y") + 
  #facet_wrap(~ improvement + station, scales = "free_y", nrow = 3) + 
  labs(x = "Date", y = "Discharge (units)",
       color = "Discharge Type") + 
  scale_color_manual(values = c(
    "naive_assim" = "orange",
    "q_assim" = "steelblue",
    "open_loop" = "ivory4",
    "usgs" = "black",
    "swot" = "red3"
  ), labels = c("Naive_LETKF", "Modified_LETKF", "Open-loop", "USGS", "SWOT")) +
  theme_small + 
  theme(legend.title = element_blank())

ggsave("./fig/14d_timeseries_naive_LETKF_modf_LETKF_PERU.png",
       width = 10.2, height = 5.3, units = "in", dpi = 600)



ggplot() + 
  geom_line(data = plot_data_letkf[type != "swot"], aes(x = date, y = discharge, color = type), na.rm = TRUE) +
  geom_point(data = plot_data_letkf[type == "swot"], aes(x = date, y = discharge, color = type),
             shape = 16, size = 1, na.rm = TRUE) +
  geom_line(na.rm = TRUE) +
  #facet_grid(improvement~station, scales = "free_y") + 
  facet_wrap(~ station, scales = "free_y", nrow = 3) + 
  labs(x = "Date", y = "Discharge (units)",
       color = "Discharge Type") + 
  scale_color_manual(values = c(
    "naive_assim" = "orange",
    "q_assim" = "steelblue",
    "open_loop" = "ivory4",
    "usgs" = "black",
    "swot" = "red3"
  ), labels = c("Naive_LETKF", "Modified_LETKF", "Open-loop", "USGS", "SWOT")) +
  theme_small + 
  theme(legend.title = element_blank())




# Get 24 random stations
sample_stations <- sample(unique(plot_data_letkf$station), 24)

# Subset the data
plot_subset <- plot_data_letkf[station %in% sample_stations]

# Plot
ggplot() + 
  geom_line(data = plot_subset[type != "swot"], aes(x = date, y = discharge, color = type), na.rm = TRUE) +
  geom_point(data = plot_subset[type == "swot"], aes(x = date, y = discharge, color = type),
             shape = 16, size = 1, na.rm = TRUE) +
  facet_wrap(~ station, scales = "free_y", nrow = 3) + 
  labs(x = "Date", y = "Discharge (units)", color = "Discharge Type") + 
  scale_color_manual(values = c(
    "naive_assim" = "orange",
    "q_assim" = "steelblue",
    "open_loop" = "ivory4",
    "usgs" = "black",
    "swot" = "red3"
  ), labels = c("Naive_LETKF", "Modified_LETKF", "Open-loop", "USGS", "SWOT")) +
  theme_small + 
  theme(legend.title = element_blank())





# Get the sorted unique station names
all_stations <- sort(unique(plot_data_letkf$station))
next_stations <- all_stations[25:48]
plot_subset <- plot_data_letkf[station %in% next_stations]

ggplot() + 
  geom_line(data = plot_subset[type != "swot"], aes(x = date, y = discharge, color = type), na.rm = TRUE) +
  geom_point(data = plot_subset[type == "swot"], aes(x = date, y = discharge, color = type),
             shape = 16, size = 1, na.rm = TRUE) +
  facet_wrap(~ station, scales = "free_y", nrow = 3) + 
  labs(x = "Date", y = "Discharge (units)", color = "Discharge Type") + 
  scale_color_manual(values = c(
    "naive_assim" = "orange",
    "q_assim" = "steelblue",
    "open_loop" = "ivory4",
    "usgs" = "black",
    "swot" = "red3"
  ), labels = c("Naive_LETKF", "Modified_LETKF", "Open-loop", "USGS", "SWOT")) +
  theme_small + 
  theme(legend.title = element_blank())






################################################################################
# DIAGNOSTIC ANALYSIS: WHY DOES PERFECT ASSIMILATION DEGRADE SOME REACHES?
################################################################################

library(data.table)
library(ggplot2)
library(patchwork)

# Five stations identified as having degraded performance
problem_stations <- c("OLD_S", "SMITH", "CALHO", "RADFO", "Sewar")

# Work on a separate copy; retain the original merged_all
diag_dt <- copy(merged_all[station %chin% problem_stations])

# Ensure dates are in Date format
diag_dt[, date := as.Date(date)]

# Sort observations chronologically
setorder(diag_dt, station, date)

# Check that all five stations are present
cat("\nStations available for diagnostic analysis:\n")
print(unique(diag_dt$station))

cat("\nNumber of observations per station:\n")
print(diag_dt[, .N, by = station])


# ------------------------------------------------------------------------------
# 1. PERFORMANCE METRICS: OPEN-LOOP VS PERFECT ASSIMILATION
# ------------------------------------------------------------------------------

# Calculate metrics using paired, non-missing observations
diagnostic_metrics <- function(obs, sim) {
  
  valid <- complete.cases(obs, sim)
  obs <- obs[valid]
  sim <- sim[valid]
  
  n <- length(obs)
  
  if (n < 3) {
    return(list(
      N = n, RMSE = NA_real_, NRMSE = NA_real_,
      NSE = NA_real_, KGE = NA_real_,
      Bias = NA_real_, rBias = NA_real_,
      Correlation = NA_real_,
      Variability_ratio = NA_real_,
      Mean_ratio = NA_real_,
      Lag1_error_correlation = NA_real_
    ))
  }
  
  error <- sim - obs
  
  rmse_val <- sqrt(mean(error^2))
  bias_val <- mean(error)
  
  # Correlation
  r <- if (sd(obs) > 0 && sd(sim) > 0) {
    cor(sim, obs)
  } else {
    NA_real_
  }
  
  # KGE components
  beta <- if (mean(obs) != 0) mean(sim) / mean(obs) else NA_real_
  
  gamma <- if (mean(obs) != 0 && mean(sim) != 0 &&
               sd(obs) > 0) {
    (sd(sim) / mean(sim)) / (sd(obs) / mean(obs))
  } else {
    NA_real_
  }
  
  kge_val <- if (is.finite(r) && is.finite(beta) && is.finite(gamma)) {
    1 - sqrt((r - 1)^2 + (beta - 1)^2 + (gamma - 1)^2)
  } else {
    NA_real_
  }
  
  nse_val <- if (sum((obs - mean(obs))^2) > 0) {
    1 - sum(error^2) / sum((obs - mean(obs))^2)
  } else {
    NA_real_
  }
  
  # Correlation between errors at consecutive available observations
  lag1_error_corr <- if (n >= 4 && sd(error[-n]) > 0 &&
                         sd(error[-1]) > 0) {
    cor(error[-n], error[-1])
  } else {
    NA_real_
  }
  
  list(
    N = n,
    RMSE = rmse_val,
    NRMSE = rmse_val / mean(obs) * 100,
    NSE = nse_val,
    KGE = kge_val,
    Bias = bias_val,
    rBias = bias_val / mean(obs) * 100,
    Correlation = r,
    Variability_ratio = sd(sim) / sd(obs),
    Mean_ratio = mean(sim) / mean(obs),
    Lag1_error_correlation = lag1_error_corr
  )
}


# Calculate metrics for both simulations
station_metrics <- diag_dt[, {
  
  open_metrics <- diagnostic_metrics(usgs, open_loop)
  perfect_metrics <- diagnostic_metrics(usgs, perfect_assim)
  
  open_dt <- as.data.table(open_metrics)
  perfect_dt <- as.data.table(perfect_metrics)
  
  open_dt[, model := "Open-loop"]
  perfect_dt[, model := "Perfect assimilation"]
  
  rbind(open_dt, perfect_dt)
  
}, by = station]


# Put the two simulations side by side
station_metrics_wide <- dcast(
  station_metrics,
  station ~ model,
  value.var = c(
    "N", "RMSE", "NRMSE", "NSE", "KGE",
    "Bias", "rBias", "Correlation",
    "Variability_ratio", "Mean_ratio",
    "Lag1_error_correlation"
  )
)

# Calculate improvement: positive values indicate improvement
station_metrics_wide[, `:=`(
  NSE_change = `NSE_Perfect assimilation` - `NSE_Open-loop`,
  KGE_change = `KGE_Perfect assimilation` - `KGE_Open-loop`,
  NRMSE_change = `NRMSE_Open-loop` - `NRMSE_Perfect assimilation`,
  Variability_ratio_change =
    `Variability_ratio_Perfect assimilation` -
    `Variability_ratio_Open-loop`
)]

cat("\nStation-wise performance comparison:\n")
print(station_metrics_wide)


# ------------------------------------------------------------------------------
# 2. TIME-VARYING ERROR: WHEN DOES ASSIMILATION MAKE THINGS WORSE?
# ------------------------------------------------------------------------------

diag_dt[, `:=`(
  error_open = open_loop - usgs,
  error_perfect = perfect_assim - usgs,
  
  abs_error_open = abs(open_loop - usgs),
  abs_error_perfect = abs(perfect_assim - usgs)
)]

# Positive error_change means perfect assimilation has a larger absolute error
diag_dt[, error_change := abs_error_perfect - abs_error_open]

# Relative change in absolute error, in %
diag_dt[, error_change_pct := fifelse(
  abs_error_open > 0,
  100 * error_change / abs_error_open,
  NA_real_
)]

# Summary of degradation through time
time_error_summary <- diag_dt[, .(
  N = .N,
  MAE_open = mean(abs_error_open, na.rm = TRUE),
  MAE_perfect = mean(abs_error_perfect, na.rm = TRUE),
  Mean_error_change = mean(error_change, na.rm = TRUE),
  Degraded_observations_pct =
    100 * mean(error_change > 0, na.rm = TRUE)
), by = station]

cat("\nTime-varying error summary:\n")
print(time_error_summary)


# Plot observed and simulated discharge
plot_discharge <- melt(
  diag_dt,
  id.vars = c("date", "station"),
  measure.vars = c("usgs", "open_loop", "perfect_assim"),
  variable.name = "simulation",
  value.name = "discharge"
)

plot_discharge[, simulation := factor(
  simulation,
  levels = c("usgs", "open_loop", "perfect_assim"),
  labels = c("USGS", "Open-loop", "Perfect assimilation")
)]

p_timeseries <- ggplot(
  plot_discharge,
  aes(x = date, y = discharge, colour = simulation)
) +
  geom_line(linewidth = 0.45, na.rm = TRUE) +
  facet_wrap(~station, scales = "free_y", ncol = 2) +
  labs(
    x = "Date",
    y = expression("Discharge (m"^3*"/s)"),
    colour = NULL,
    title = "Observed and simulated discharge at degraded reaches"
  ) +
  theme_matplotlib +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

print(p_timeseries)


# Plot the difference in absolute error
p_error_change <- ggplot(
  diag_dt,
  aes(x = date, y = error_change)
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
  geom_line(linewidth = 0.4, colour = "firebrick") +
  facet_wrap(~station, scales = "free_y", ncol = 2) +
  labs(
    x = "Date",
    y = expression(
      "|Error|"[perfect] - "|Error|"[open]
    ),
    title = "Change in absolute error due to perfect assimilation"
  ) +
  theme_matplotlib +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

print(p_error_change)


# ------------------------------------------------------------------------------
# 3. FLOW-DEPENDENT DEGRADATION: LOW, MEDIUM AND HIGH FLOWS
# ------------------------------------------------------------------------------

# Define flow categories separately for each station using USGS observations
diag_dt[, `:=`(
  Q25 = quantile(usgs, 0.25, na.rm = TRUE),
  Q75 = quantile(usgs, 0.75, na.rm = TRUE)
), by = station]

diag_dt[, flow_category := fcase(
  usgs <= Q25, "Low flow",
  usgs >= Q75, "High flow",
  default = "Medium flow"
)]

diag_dt[, flow_category := factor(
  flow_category,
  levels = c("Low flow", "Medium flow", "High flow")
)]

# Compare errors across flow categories
flow_diagnostics <- diag_dt[, .(
  N = .N,
  Mean_USGS = mean(usgs, na.rm = TRUE),
  MAE_open = mean(abs_error_open, na.rm = TRUE),
  MAE_perfect = mean(abs_error_perfect, na.rm = TRUE),
  Error_change = mean(error_change, na.rm = TRUE),
  Degraded_observations_pct =
    100 * mean(error_change > 0, na.rm = TRUE)
), by = .(station, flow_category)]

cat("\nFlow-dependent degradation:\n")
print(flow_diagnostics)


# Plot flow-dependent errors
p_flow <- ggplot(
  flow_diagnostics,
  aes(x = flow_category, y = Error_change, fill = flow_category)
) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  facet_wrap(~station, scales = "free_y", ncol = 2) +
  labs(
    x = NULL,
    y = "Change in mean absolute error",
    title = "Is degradation concentrated during particular flow conditions?"
  ) +
  theme_matplotlib +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 20, hjust = 1),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

print(p_flow)


# ------------------------------------------------------------------------------
# 4. SEASONAL / MONTHLY DEGRADATION
# ------------------------------------------------------------------------------

diag_dt[, month := factor(
  format(date, "%b"),
  levels = month.abb
)]

monthly_diagnostics <- diag_dt[, .(
  N = .N,
  MAE_open = mean(abs_error_open, na.rm = TRUE),
  MAE_perfect = mean(abs_error_perfect, na.rm = TRUE),
  Error_change = mean(error_change, na.rm = TRUE),
  Degraded_observations_pct =
    100 * mean(error_change > 0, na.rm = TRUE)
), by = .(station, month)]

cat("\nMonthly degradation:\n")
print(monthly_diagnostics)


# Heatmap: positive values indicate degradation
p_monthly <- ggplot(
  monthly_diagnostics,
  aes(x = month, y = station, fill = Error_change)
) +
  geom_tile(colour = "white", linewidth = 0.3) +
  labs(
    x = "Month",
    y = "Station",
    fill = "Error change",
    title = "Monthly pattern of assimilation-related degradation"
  ) +
  theme_matplotlib +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

print(p_monthly)


# ------------------------------------------------------------------------------
# 5. SAVE DIAGNOSTIC OUTPUTS
# ------------------------------------------------------------------------------

dir.create("./fig", showWarnings = FALSE, recursive = TRUE)
dir.create("./output/diagnostics", showWarnings = FALSE, recursive = TRUE)

fwrite(
  station_metrics_wide,
  "./output/diagnostics/degraded_station_metrics.csv"
)

fwrite(
  time_error_summary,
  "./output/diagnostics/time_error_summary.csv"
)

fwrite(
  flow_diagnostics,
  "./output/diagnostics/flow_dependent_errors.csv"
)

fwrite(
  monthly_diagnostics,
  "./output/diagnostics/monthly_errors.csv"
)

fwrite(
  diag_dt,
  "./output/diagnostics/daily_error_diagnostics.csv"
)

ggsave(
  "./fig/degraded_reaches_timeseries.png",
  p_timeseries, width = 10, height = 8, dpi = 400
)

ggsave(
  "./fig/degraded_reaches_error_change.png",
  p_error_change, width = 10, height = 8, dpi = 400
)

ggsave(
  "./fig/degraded_reaches_flow_diagnostics.png",
  p_flow, width = 10, height = 8, dpi = 400
)

ggsave(
  "./fig/degraded_reaches_monthly_diagnostics.png",
  p_monthly, width = 9, height = 4.5, dpi = 400
)

################################################################################
# END OF DIAGNOSTIC ANALYSIS
################################################################################



################################################################################
# SWOT TEMPORAL SAMPLING FREQUENCY AT EACH STATION
################################################################################


# Calculate SWOT revisit intervals for each station
swot_frequency_summary <- swot_dates[, {
  
  intervals <- as.numeric(diff(date))
  
  list(
    first_SWOT_date = min(date),
    last_SWOT_date = max(date),
    n_SWOT_observations = .N,
    
    mean_revisit_days = if (length(intervals) > 0)
      mean(intervals) else NA_real_,
    
    median_revisit_days = if (length(intervals) > 0)
      median(intervals) else NA_real_,
    
    min_revisit_days = if (length(intervals) > 0)
      min(intervals) else NA_real_,
    
    max_revisit_days = if (length(intervals) > 0)
      max(intervals) else NA_real_,
    
    sd_revisit_days = if (length(intervals) > 1)
      sd(intervals) else NA_real_,
    
    gaps_gt_10_days = sum(intervals > 10, na.rm = TRUE),
    gaps_gt_20_days = sum(intervals > 20, na.rm = TRUE)
  )
  
}, by = station]


# Calculate the number of days in the study period
total_period <- swot_frequency_dt[, .(
  total_days = uniqueN(date)
), by = station]


# Merge the total period with the SWOT frequency summary
swot_frequency_summary <- total_period[
  swot_frequency_summary,
  on = "station"
]


# Calculate percentage of days with SWOT observations
swot_frequency_summary[, observation_frequency_pct :=
                         100 * n_SWOT_observations / total_days
]


# Display results
print(swot_frequency_summary)


# Save results
fwrite(
  swot_frequency_summary,
  "./output/diagnostics/swot_frequency_summary.csv"
)










################################################################################
# SWOT ASSIMILATION DEGRADATION DIAGNOSTICS
#
# Objective:
# Investigate why perfect assimilation (USGS substituted for SWOT observations
# at the actual SWOT observation times) degrades discharge estimates at
# selected reaches.
#
# Analyses:
# 1. SWOT observation frequency and revisit intervals
# 2. Data coverage and zero/missing-value checks
# 3. Open-loop vs perfect-assimilation performance
# 4. Flow-dependent degradation
# 5. Error as a function of time since the last SWOT observation
# 6. Interaction between flow conditions and SWOT sampling age
# 7. Monthly degradation
################################################################################


# ------------------------------------------------------------------------------
# 0. LOAD LIBRARIES AND FUNCTIONS
# ------------------------------------------------------------------------------

library(data.table)
library(ggplot2)
library(tidyr)
library(dplyr)
library(patchwork)
library(hydroGOF)
library(reshape2)

source("src/palettes.R")
source("src/graphics.R")
source("src/themes.R")


# Create output directories
dir.create("./output/diagnostics",
           showWarnings = FALSE, recursive = TRUE)

dir.create("./fig/diagnostics",
           showWarnings = FALSE, recursive = TRUE)


# Stations showing degradation
problem_stations <- c("OLD_S", "SMITH", "CALHO", "RADFO", "Sewar")


# ------------------------------------------------------------------------------
# 1. READ ORIGINAL DATASETS
# ------------------------------------------------------------------------------

q_assim <- fread("./output/assimilated_q.csv")

swot <- fread("./data/preprocessed/swot.csv")

usgs <- fread("./data/preprocessed/usgs.csv")

open_loop <- fread("./output/openloop_q.csv")

bas_run_assim <- fread("./output/experiment4_routed_discharge.csv")

perfect_assim <- fread("./output/perfect_assimilated_q.csv")

naive_assim <- fread("./output/naive_assimilated_q.csv")


# ------------------------------------------------------------------------------
# 2. STANDARDISE DATE FORMATS
# ------------------------------------------------------------------------------

# Convert dates to Date format before merging.
# This avoids mismatches between character and Date columns.

if ("V1" %in% names(q_assim)) {
  setnames(q_assim, "V1", "date")
}

if ("V1" %in% names(perfect_assim)) {
  setnames(perfect_assim, "V1", "date")
}

if ("V1" %in% names(naive_assim)) {
  setnames(naive_assim, "V1", "date")
}

if ("V1" %in% names(open_loop)) {
  setnames(open_loop, "V1", "date")
}

for (dt_name in c(
  "q_assim", "swot", "usgs", "open_loop",
  "perfect_assim", "naive_assim"
)) {
  get(dt_name)[, date := as.Date(as.character(date))]
}

bas_run_assim[, date := as.Date(as.character(date))]


# ------------------------------------------------------------------------------
# 3. MERGE ASSIMILATION DATASETS
# ------------------------------------------------------------------------------

q_assim[, name := "q_assim"]

perfect_assim[, name := "perfect_assim"]

naive_assim[, name := "naive_assim"]


assim_dat <- rbindlist(
  list(q_assim, perfect_assim, naive_assim),
  use.names = TRUE,
  fill = TRUE
)


assim_dat_long <- melt(
  assim_dat,
  id.vars = c("date", "name"),
  variable.name = "station",
  value.name = "discharge"
)


assim_dat_wide <- dcast(
  assim_dat_long,
  date + station ~ name,
  value.var = "discharge"
)


# Add routed assimilation output
bas_run_assim <- bas_run_assim[, .(
  date,
  station = gauge,
  br_assim = posterior_cms
)]


assim_dat2 <- bas_run_assim[
  assim_dat_wide,
  on = .(date, station)
]


# Open-loop discharge
open_loop_long <- melt(
  open_loop,
  id.vars = "date",
  variable.name = "station",
  value.name = "open_loop"
)

setDT(open_loop_long)

assim_dat3 <- open_loop_long[
  assim_dat2,
  on = .(date, station)
]


# USGS discharge
usgs_long <- melt(
  usgs,
  id.vars = "date",
  variable.name = "station",
  value.name = "usgs"
)

setDT(usgs_long)

assim_dat4 <- usgs_long[
  assim_dat3,
  on = .(date, station)
]


# ------------------------------------------------------------------------------
# 4. EXTRACT ACTUAL SWOT OBSERVATION DATES
# ------------------------------------------------------------------------------

# IMPORTANT:
# Do this BEFORE filtering observations based on USGS availability.
#
# Every non-missing SWOT value represents a date when SWOT provides an
# observation at that particular station.

swot_long <- melt(
  swot,
  id.vars = "date",
  variable.name = "station",
  value.name = "swot"
)

setDT(swot_long)
# Retain actual non-missing SWOT observations
swot_dates <- unique(
  swot_long[
    !is.na(swot) & is.finite(swot),
    .(station, date)
  ]
)


setorder(swot_dates, station, date)


# Check SWOT observation dates
cat("\nNumber of SWOT observations per station:\n")

print(
  swot_dates[, .(n_SWOT_observations = .N), by = station]
)


# ------------------------------------------------------------------------------
# 5. CREATE THE COMPLETE MERGED DATASET
# ------------------------------------------------------------------------------

merged_all <- swot_long[
  assim_dat4,
  on = .(date, station)
]


# The columns from swot_long and assim_dat4 have been joined.
# Rename only if the original names are present.

print(names(merged_all))


# Remove negative USGS discharge values
merged_all[usgs < 0, usgs := NA_real_]


# Sort
setorder(merged_all, station, date)


# Retain the five stations of interest
diag_dt <- copy(
  merged_all[station %chin% problem_stations]
)


cat("\nStations available:\n")
print(unique(diag_dt$station))


# ------------------------------------------------------------------------------
# 6. SWOT OBSERVATION FREQUENCY AND REVISIT INTERVALS
# ------------------------------------------------------------------------------

# Use the actual observation dates from swot_dates.
# Numeric conversion ensures consistent types across data.table groups.

swot_frequency_summary <- swot_dates[, {
  
  intervals <- as.numeric(diff(date))
  
  list(
    first_SWOT_date = min(date),
    last_SWOT_date = max(date),
    
    n_SWOT_observations = .N,
    
    mean_revisit_days = if (length(intervals) > 0)
      mean(intervals) else NA_real_,
    
    median_revisit_days = if (length(intervals) > 0)
      median(intervals) else NA_real_,
    
    min_revisit_days = if (length(intervals) > 0)
      min(intervals) else NA_real_,
    
    max_revisit_days = if (length(intervals) > 0)
      max(intervals) else NA_real_,
    
    sd_revisit_days = if (length(intervals) > 1)
      sd(intervals) else NA_real_,
    
    gaps_gt_10_days = sum(intervals > 10, na.rm = TRUE),
    
    gaps_gt_20_days = sum(intervals > 20, na.rm = TRUE)
  )
  
}, by = station]


# Calculate the total number of calendar days in the simulation period
total_period <- diag_dt[, .(
  first_date = min(date, na.rm = TRUE),
  last_date = max(date, na.rm = TRUE)
), by = station]

total_period[, total_days :=
               as.integer(last_date - first_date) + 1
]


# Merge observation frequency and study-period information
swot_frequency_summary <- total_period[
  swot_frequency_summary,
  on = "station"
]


# Percentage of calendar days with a SWOT observation
swot_frequency_summary[, observation_frequency_pct :=
                         100 * n_SWOT_observations / total_days
]


cat("\nSWOT frequency summary:\n")
print(swot_frequency_summary)


# Individual revisit intervals
swot_intervals <- swot_dates[, .(
  interval_days = as.numeric(diff(date))
), by = station]


cat("\nIndividual SWOT revisit intervals:\n")
print(swot_intervals)


fwrite(
  swot_frequency_summary,
  "./output/diagnostics/swot_frequency_summary.csv"
)

fwrite(
  swot_intervals,
  "./output/diagnostics/swot_revisit_intervals.csv"
)


# ------------------------------------------------------------------------------
# 7. DATA COVERAGE AND QUALITY CHECKS
# ------------------------------------------------------------------------------

coverage_check <- diag_dt[, .(
  first_date = min(date, na.rm = TRUE),
  last_date = max(date, na.rm = TRUE),
  
  total_rows = .N,
  
  valid_USGS = sum(!is.na(usgs)),
  valid_open_loop = sum(!is.na(open_loop)),
  valid_perfect = sum(!is.na(perfect_assim)),
  
  zero_USGS = sum(usgs == 0, na.rm = TRUE),
  zero_open_loop = sum(open_loop == 0, na.rm = TRUE),
  zero_perfect = sum(perfect_assim == 0, na.rm = TRUE),
  
  negative_USGS = sum(usgs < 0, na.rm = TRUE),
  negative_open_loop = sum(open_loop < 0, na.rm = TRUE),
  negative_perfect = sum(perfect_assim < 0, na.rm = TRUE)
), by = station]


cat("\nData coverage:\n")
print(coverage_check)


# Dates with zero perfect-assimilation discharge
zero_perfect_dates <- diag_dt[
  !is.na(perfect_assim) & perfect_assim == 0,
  .(date, station, usgs, open_loop, perfect_assim)
]


# Dates with missing perfect-assimilation discharge
missing_perfect_dates <- diag_dt[
  is.na(perfect_assim),
  .(date, station, usgs, open_loop, perfect_assim)
]


# Common paired observations for fair comparison
paired_coverage <- diag_dt[, .(
  N_USGS_open = sum(complete.cases(usgs, open_loop)),
  N_USGS_perfect = sum(complete.cases(usgs, perfect_assim)),
  N_all_three = sum(complete.cases(usgs, open_loop, perfect_assim))
), by = station]


cat("\nPaired observation coverage:\n")
print(paired_coverage)


fwrite(
  coverage_check,
  "./output/diagnostics/data_coverage_check.csv"
)

fwrite(
  paired_coverage,
  "./output/diagnostics/paired_data_coverage.csv"
)

fwrite(
  zero_perfect_dates,
  "./output/diagnostics/zero_perfect_assimilation_dates.csv"
)

fwrite(
  missing_perfect_dates,
  "./output/diagnostics/missing_perfect_assimilation_dates.csv"
)


# ------------------------------------------------------------------------------
# 8. CALCULATE OPEN-LOOP AND PERFECT-ASSIMILATION METRICS
# ------------------------------------------------------------------------------

notebook_kge <- function(sim, obs) {
  
  valid <- complete.cases(sim, obs)
  
  s <- sim[valid]
  o <- obs[valid]
  
  if (length(s) < 3 ||
      mean(o) == 0 ||
      mean(s) == 0 ||
      sd(o) == 0 ||
      sd(s) == 0) {
    return(NA_real_)
  }
  
  r <- cor(s, o)
  
  beta <- mean(s) / mean(o)
  
  gamma <- (sd(s) / mean(s)) /
    (sd(o) / mean(o))
  
  1 - sqrt(
    (r - 1)^2 +
      (beta - 1)^2 +
      (gamma - 1)^2
  )
}


compute_metrics <- function(obs, sim) {
  
  valid <- complete.cases(obs, sim)
  
  obs <- obs[valid]
  sim <- sim[valid]
  
  if (length(obs) < 3) {
    return(list(
      N = length(obs),
      RMSE = NA_real_,
      NRMSE = NA_real_,
      NSE = NA_real_,
      KGE = NA_real_,
      Bias = NA_real_,
      rBias = NA_real_
    ))
  }
  
  rmse_value <- sqrt(mean((sim - obs)^2))
  
  bias_value <- mean(sim - obs)
  
  nse_value <- if (sum((obs - mean(obs))^2) > 0) {
    1 - sum((sim - obs)^2) /
      sum((obs - mean(obs))^2)
  } else {
    NA_real_
  }
  
  list(
    N = length(obs),
    RMSE = rmse_value,
    NRMSE = rmse_value / mean(obs) * 100,
    NSE = nse_value,
    KGE = notebook_kge(sim, obs),
    Bias = bias_value,
    rBias = bias_value / mean(obs) * 100
  )
}


station_metrics <- diag_dt[, {
  
  # Use identical dates for both model comparisons
  valid <- complete.cases(usgs, open_loop, perfect_assim)
  
  obs <- usgs[valid]
  open <- open_loop[valid]
  perfect <- perfect_assim[valid]
  
  open_metrics <- compute_metrics(obs, open)
  
  perfect_metrics <- compute_metrics(obs, perfect)
  
  open_dt <- as.data.table(open_metrics)
  perfect_dt <- as.data.table(perfect_metrics)
  
  open_dt[, model := "Open-loop"]
  perfect_dt[, model := "Perfect assimilation"]
  
  rbind(open_dt, perfect_dt)
  
}, by = station]


# 1. Ensure data.table format
setDT(station_metrics)

# 2. Reshape using data.table::dcast explicitly
station_metrics_wide <- data.table::dcast(
  station_metrics,
  station ~ model,
  value.var = c("N", "RMSE", "NRMSE", "NSE", "KGE", "Bias", "rBias")
)


station_metrics_wide[, `:=`(
  
  NSE_change =
    `NSE_Perfect assimilation` -
    `NSE_Open-loop`,
  
  KGE_change =
    `KGE_Perfect assimilation` -
    `KGE_Open-loop`,
  
  NRMSE_change =
    `NRMSE_Open-loop` -
    `NRMSE_Perfect assimilation`,
  
  # Positive values mean relative bias magnitude improved
  rBias_improvement =
    abs(`rBias_Open-loop`) -
    abs(`rBias_Perfect assimilation`)
  
)]


cat("\nStation performance comparison:\n")
print(station_metrics_wide)


fwrite(
  station_metrics_wide,
  "./output/diagnostics/station_performance_comparison.csv"
)


# ------------------------------------------------------------------------------
# 9. CALCULATE DAILY ERRORS
# ------------------------------------------------------------------------------

# Retain common valid observations for error comparisons
paired_dt <- copy(
  diag_dt[
    complete.cases(usgs, open_loop, perfect_assim)
  ]
)


paired_dt[, `:=`(
  
  error_open = open_loop - usgs,
  
  error_perfect = perfect_assim - usgs,
  
  abs_error_open = abs(open_loop - usgs),
  
  abs_error_perfect = abs(perfect_assim - usgs)
  
)]


# Positive error_change means perfect assimilation is worse
paired_dt[, error_change :=
            abs_error_perfect - abs_error_open
]


paired_dt[, relative_error_change :=
            100 * error_change / pmax(abs(usgs), 1e-6)
]


# Summary by station
time_error_summary <- paired_dt[, .(
  
  N = .N,
  
  MAE_open = mean(abs_error_open),
  
  MAE_perfect = mean(abs_error_perfect),
  
  Mean_error_change = mean(error_change),
  
  Median_error_change = median(error_change),
  
  Degraded_observations_pct =
    100 * mean(error_change > 0)
  
), by = station]


print(time_error_summary)


fwrite(
  time_error_summary,
  "./output/diagnostics/time_error_summary.csv"
)


# ------------------------------------------------------------------------------
# 10. PLOT OBSERVED AND SIMULATED DISCHARGE
# ------------------------------------------------------------------------------

plot_discharge <- melt(
  paired_dt,
  id.vars = c("date", "station"),
  measure.vars = c("usgs", "open_loop", "perfect_assim"),
  variable.name = "simulation",
  value.name = "discharge"
)

setDT(plot_discharge)
plot_discharge[, simulation := factor(
  simulation,
  levels = c("usgs", "open_loop", "perfect_assim"),
  labels = c("USGS", "Open-loop", "Perfect assimilation")
)]


p_timeseries <- ggplot(
  plot_discharge,
  aes(x = date, y = discharge, colour = simulation)
) +
  
  geom_line(linewidth = 0.45, na.rm = TRUE) +
  
  facet_wrap(
    ~station,
    scales = "free_y",
    ncol = 2
  ) +
  
  labs(
    x = "Date",
    y = expression("Discharge (m"^3*"/s)"),
    colour = NULL,
    title = "Observed and simulated discharge at degraded reaches"
  ) +
  
  theme_matplotlib +
  
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold", hjust = 0.5)
  )


print(p_timeseries)


# ------------------------------------------------------------------------------
# 11. PLOT CHANGE IN ABSOLUTE ERROR THROUGH TIME
# ------------------------------------------------------------------------------

p_error_change <- ggplot(
  paired_dt,
  aes(x = date, y = error_change)
) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "black"
  ) +
  
  geom_line(
    linewidth = 0.4,
    colour = "firebrick"
  ) +
  
  facet_wrap(
    ~station,
    scales = "free_y",
    ncol = 2
  ) +
  
  labs(
    x = "Date",
    y = expression(
      "|Error|"[perfect] - "|Error|"[open]
    ),
    title = "Change in absolute error due to perfect assimilation"
  ) +
  
  theme_matplotlib +
  
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5)
  )


print(p_error_change)


# ------------------------------------------------------------------------------
# 12. FLOW-DEPENDENT DEGRADATION
# ------------------------------------------------------------------------------

# Define flow thresholds separately for each station
paired_dt[, `:=`(
  
  Q25 = as.numeric(
    quantile(usgs, 0.25, na.rm = TRUE)
  ),
  
  Q75 = as.numeric(
    quantile(usgs, 0.75, na.rm = TRUE)
  )
  
), by = station]


paired_dt[, flow_category := fcase(
  
  usgs <= Q25, "Low flow",
  
  usgs >= Q75, "High flow",
  
  default = "Medium flow"
  
)]


paired_dt[, flow_category := factor(
  flow_category,
  levels = c("Low flow", "Medium flow", "High flow")
)]


flow_diagnostics <- paired_dt[, .(
  
  N = .N,
  
  Mean_USGS = mean(usgs),
  
  MAE_open = mean(abs_error_open),
  
  MAE_perfect = mean(abs_error_perfect),
  
  Mean_error_change = mean(error_change),
  
  Median_error_change = median(error_change),
  
  Degraded_observations_pct =
    100 * mean(error_change > 0)
  
), by = .(station, flow_category)]


cat("\nFlow-dependent degradation:\n")
print(flow_diagnostics)


p_flow <- ggplot(
  flow_diagnostics,
  aes(
    x = flow_category,
    y = Mean_error_change,
    fill = flow_category
  )
) +
  
  geom_col(width = 0.7) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  
  facet_wrap(
    ~station,
    scales = "free_y",
    ncol = 2
  ) +
  
  labs(
    x = NULL,
    y = "Change in mean absolute error",
    title = "Flow-dependent degradation"
  ) +
  
  theme_matplotlib +
  
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 20, hjust = 1),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )


print(p_flow)


fwrite(
  flow_diagnostics,
  "./output/diagnostics/flow_dependent_errors.csv"
)


# ------------------------------------------------------------------------------
# 13. CALCULATE TIME SINCE THE LAST SWOT OBSERVATION
# ------------------------------------------------------------------------------

# IMPORTANT:
# Calculate this using the actual non-missing SWOT observation dates.
# The calculation is performed for every date in the daily discharge series.

paired_dt[, days_since_swot := {
  
  obs_dates <- swot_dates[
    station == .BY$station,
    date
  ]
  
  if (length(obs_dates) == 0) {
    
    rep(NA_integer_, .N)
    
  } else {
    
    obs_index <- findInterval(
      as.numeric(date),
      as.numeric(obs_dates)
    )
    
    result <- rep(NA_integer_, .N)
    
    valid_index <- obs_index > 0
    
    result[valid_index] <- as.integer(
      date[valid_index] -
        obs_dates[obs_index[valid_index]]
    )
    
    result
  }
  
}, by = station]


# Summarise time since last SWOT observation
sampling_age_summary <- paired_dt[, .(
  
  N = .N,
  
  mean_days_since_SWOT =
    mean(days_since_swot, na.rm = TRUE),
  
  median_days_since_SWOT =
    median(days_since_swot, na.rm = TRUE),
  
  maximum_days_since_SWOT =
    max(days_since_swot, na.rm = TRUE)
  
), by = station]


print(sampling_age_summary)


# Group sampling age
paired_dt[, sampling_age := fcase(
  
  days_since_swot == 0, "Observation day",
  
  days_since_swot <= 5, "1-5 days",
  
  days_since_swot <= 10, "6-10 days",
  
  days_since_swot <= 15, "11-15 days",
  
  days_since_swot > 15, ">15 days",
  
  default = NA_character_
  
)]


paired_dt[, sampling_age := factor(
  sampling_age,
  levels = c(
    "Observation day",
    "1-5 days",
    "6-10 days",
    "11-15 days",
    ">15 days"
  )
)]


# ------------------------------------------------------------------------------
# 14. ERROR AS A FUNCTION OF TIME SINCE LAST SWOT OBSERVATION
# ------------------------------------------------------------------------------

sampling_age_results <- paired_dt[
  !is.na(sampling_age),
  .(
    
    N = .N,
    
    MAE_open = mean(abs_error_open),
    
    MAE_perfect = mean(abs_error_perfect),
    
    Mean_error_change = mean(error_change),
    
    Median_error_change = median(error_change),
    
    Degradation_frequency_pct =
      100 * mean(error_change > 0)
    
  ),
  by = .(station, sampling_age)
]


cat("\nError by time since last SWOT observation:\n")
print(sampling_age_results)


p_sampling_age <- ggplot(
  sampling_age_results,
  aes(
    x = sampling_age,
    y = Mean_error_change,
    group = station
  )
) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "black"
  ) +
  
  geom_point(size = 2.5) +
  
  geom_line(linewidth = 0.5) +
  
  facet_wrap(
    ~station,
    scales = "free_y",
    ncol = 2
  ) +
  
  labs(
    x = "Days since last SWOT observation",
    y = "Change in mean absolute error",
    title = "Assimilation degradation versus SWOT sampling age"
  ) +
  
  theme_matplotlib +
  
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )


print(p_sampling_age)


fwrite(
  sampling_age_results,
  "./output/diagnostics/error_by_swot_sampling_age.csv"
)


# ------------------------------------------------------------------------------
# 15. INTERACTION BETWEEN FLOW CONDITIONS AND SWOT SAMPLING AGE
# ------------------------------------------------------------------------------

flow_sampling_results <- paired_dt[
  !is.na(sampling_age),
  .(
    
    N = .N,
    
    MAE_open = mean(abs_error_open),
    
    MAE_perfect = mean(abs_error_perfect),
    
    Mean_error_change = mean(error_change),
    
    Median_error_change = median(error_change),
    
    Degradation_frequency_pct =
      100 * mean(error_change > 0)
    
  ),
  by = .(station, flow_category, sampling_age)
]


cat("\nFlow and SWOT sampling-age interaction:\n")
print(flow_sampling_results)


# High-flow heatmap
p_highflow_sampling <- ggplot(
  
  flow_sampling_results[
    flow_category == "High flow"
  ],
  
  aes(
    x = sampling_age,
    y = station,
    fill = Mean_error_change
  )
  
) +
  
  geom_tile(
    colour = "white"
  ) +
  
  labs(
    x = "Days since last SWOT observation",
    y = "Station",
    fill = "Mean error change",
    title = "High-flow degradation versus SWOT sampling age"
  ) +
  
  theme_matplotlib +
  
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )


print(p_highflow_sampling)


fwrite(
  flow_sampling_results,
  "./output/diagnostics/flow_sampling_interaction.csv"
)


# ------------------------------------------------------------------------------
# 16. MONTHLY DEGRADATION
# ------------------------------------------------------------------------------

paired_dt[, month := factor(
  format(date, "%b"),
  levels = month.abb
)]


monthly_diagnostics <- paired_dt[, .(
  
  N = .N,
  
  MAE_open = mean(abs_error_open),
  
  MAE_perfect = mean(abs_error_perfect),
  
  Mean_error_change = mean(error_change),
  
  Median_error_change = median(error_change),
  
  Degraded_observations_pct =
    100 * mean(error_change > 0)
  
), by = .(station, month)]


p_monthly <- ggplot(
  monthly_diagnostics,
  aes(
    x = month,
    y = station,
    fill = Mean_error_change
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.3
  ) +
  
  labs(
    x = "Month",
    y = "Station",
    fill = "Mean error change",
    title = "Monthly pattern of assimilation degradation"
  ) +
  
  theme_matplotlib +
  
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )


print(p_monthly)


fwrite(
  monthly_diagnostics,
  "./output/diagnostics/monthly_errors.csv"
)


# ------------------------------------------------------------------------------
# 17. IDENTIFY DATES WITH THE LARGEST DEGRADATION
# ------------------------------------------------------------------------------

largest_degradation <- paired_dt[
  order(-error_change),
  head(.SD, 10),
  by = station,
  .SDcols = c(
    "date",
    "usgs",
    "open_loop",
    "perfect_assim",
    "days_since_swot",
    "flow_category",
    "error_open",
    "error_perfect",
    "error_change"
  )
]


cat("\nTen dates with the largest degradation at each station:\n")
print(largest_degradation)


fwrite(
  largest_degradation,
  "./output/diagnostics/largest_degradation_dates.csv"
)


# ------------------------------------------------------------------------------
# 18. SAVE ALL FIGURES
# ------------------------------------------------------------------------------

ggsave(
  "./fig/diagnostics/degraded_reaches_timeseries.png",
  p_timeseries,
  width = 10,
  height = 8,
  dpi = 400
)


ggsave(
  "./fig/diagnostics/degraded_reaches_error_change.png",
  p_error_change,
  width = 10,
  height = 8,
  dpi = 400
)


ggsave(
  "./fig/diagnostics/degraded_reaches_flow_diagnostics.png",
  p_flow,
  width = 10,
  height = 8,
  dpi = 400
)


ggsave(
  "./fig/diagnostics/degradation_by_swot_sampling_age.png",
  p_sampling_age,
  width = 10,
  height = 8,
  dpi = 400
)


ggsave(
  "./fig/diagnostics/highflow_degradation_swot_sampling.png",
  p_highflow_sampling,
  width = 9,
  height = 5,
  dpi = 400
)


ggsave(
  "./fig/diagnostics/degraded_reaches_monthly_diagnostics.png",
  p_monthly,
  width = 9,
  height = 5,
  dpi = 400
)

# ============================================================
# SWOT observation frequency during the evaluation period
# ============================================================

library(data.table)

# Evaluation period
start_date <- as.Date("2023-10-01")
end_date   <- as.Date("2024-09-30")

total_calendar_days <- as.integer(end_date - start_date) + 1L

# Ensure consistent date and station types
swot_long[, date := as.Date(date)]
swot_long[, station := as.character(station)]

diag_dt[, date := as.Date(date)]
diag_dt[, station := as.character(station)]

# 1. Extract valid SWOT observation dates within the evaluation period
swot_dates_eval <- unique(
  swot_long[
    date >= start_date &
      date <= end_date &
      !is.na(swot_discharge) &
      is.finite(swot_discharge),
    .(station, date)
  ]
)

setorder(swot_dates_eval, station, date)

# 2. Calculate revisit intervals and frequency statistics
swot_frequency_eval <- swot_dates_eval[, {
  
  intervals <- as.numeric(diff(date))
  
  list(
    first_SWOT_date = min(date),
    last_SWOT_date = max(date),
    n_SWOT_observations = as.integer(.N),
    
    mean_revisit_days =
      if (length(intervals) > 0) mean(intervals) else NA_real_,
    
    median_revisit_days =
      if (length(intervals) > 0) median(intervals) else NA_real_,
    
    min_revisit_days =
      if (length(intervals) > 0) min(intervals) else NA_real_,
    
    max_revisit_days =
      if (length(intervals) > 0) max(intervals) else NA_real_,
    
    sd_revisit_days =
      if (length(intervals) > 1) sd(intervals) else NA_real_,
    
    gaps_gt_10_days =
      as.integer(sum(intervals > 10, na.rm = TRUE)),
    
    gaps_gt_20_days =
      as.integer(sum(intervals > 20, na.rm = TRUE))
  )
  
}, by = station]

# 3. Count valid USGS dates used in the performance evaluation
usgs_coverage_eval <- diag_dt[, .(
  n_valid_USGS_dates = as.integer(sum(!is.na(usgs)))
), by = station]

# 4. Count SWOT observations coinciding with valid USGS dates
swot_usgs_overlap <- diag_dt[
  !is.na(usgs) & !is.na(swot) & is.finite(swot),
  .(n_SWOT_on_valid_USGS_dates = as.integer(uniqueN(date))),
  by = station
]

# 5. Include all five stations, even if a station has no SWOT observations
problem_stations <- c("CALHO", "OLD_S", "RADFO", "SMITH", "Sewar")

swot_frequency_summary <- data.table(
  station = problem_stations
)

swot_frequency_summary <- merge(
  swot_frequency_summary,
  swot_frequency_eval,
  by = "station",
  all.x = TRUE
)

swot_frequency_summary <- merge(
  swot_frequency_summary,
  usgs_coverage_eval,
  by = "station",
  all.x = TRUE
)

swot_frequency_summary <- merge(
  swot_frequency_summary,
  swot_usgs_overlap,
  by = "station",
  all.x = TRUE
)

# Replace missing counts with zero
count_columns <- c(
  "n_SWOT_observations",
  "n_valid_USGS_dates",
  "n_SWOT_on_valid_USGS_dates",
  "gaps_gt_10_days",
  "gaps_gt_20_days"
)

for (col in count_columns) {
  set(
    swot_frequency_summary,
    which(is.na(swot_frequency_summary[[col]])),
    col,
    0L
  )
}

# 6. Calculate the two frequency measures
swot_frequency_summary[, calendar_days := total_calendar_days]

swot_frequency_summary[, calendar_frequency_pct :=
                         100 * n_SWOT_observations / calendar_days
]

swot_frequency_summary[, valid_USGS_frequency_pct :=
                         fifelse(
                           n_valid_USGS_dates > 0,
                           100 * n_SWOT_on_valid_USGS_dates / n_valid_USGS_dates,
                           NA_real_
                         )
]

# 7. Arrange the output
setcolorder(
  swot_frequency_summary,
  c(
    "station",
    "n_SWOT_observations",
    "calendar_days",
    "calendar_frequency_pct",
    "n_valid_USGS_dates",
    "n_SWOT_on_valid_USGS_dates",
    "valid_USGS_frequency_pct",
    "first_SWOT_date",
    "last_SWOT_date",
    "mean_revisit_days",
    "median_revisit_days",
    "min_revisit_days",
    "max_revisit_days",
    "sd_revisit_days",
    "gaps_gt_10_days",
    "gaps_gt_20_days"
  )
)

setorder(swot_frequency_summary, station)

cat("\nSWOT frequency during the evaluation period:\n")
print(swot_frequency_summary)

# Save results
fwrite(
  swot_frequency_summary,
  "./output/diagnostics/swot_frequency_summary_evaluation_period.csv"
)

# 8. Save individual revisit intervals
swot_intervals_eval <- swot_dates_eval[, {
  intervals <- as.numeric(diff(date))
  
  .(interval_days = intervals)
}, by = station]

fwrite(
  swot_intervals_eval,
  "./output/diagnostics/swot_revisit_intervals_evaluation_period.csv"
)


################################################################################
# END OF DIAGNOSTIC ANALYSIS
################################################################################


