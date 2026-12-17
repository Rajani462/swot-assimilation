# Generate Fig. 4 and Fig.5 for the manuscript

library(data.table)
library(ggplot2)
library(tidyr)
library(dplyr)
library(patchwork)
library(hydroGOF)
library(reshape2)


source('src/palettes.R')
source('src/graphics.R')
source('src/themes.R')
source('src/main.R')

###########################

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
combined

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
