# Generate Fig. 3, and Fig. 7 for the manuscript

library(data.table)
library(ggplot2)
library(tidyr)
library(dplyr)
library(hydroGOF)
library(reshape2)

source('src/palettes.R')
source('src/graphics.R')
source('src/themes.R')
source('src/main.R')

###########################

# read data sets ----------------------------------------------------------

q_assim <- fread("./output/assimilated_q.csv")
perfect_assim <- fread("./output/perfect_assimilated_q.csv")
naive_assim <- fread("./output/naive_assimilated_q.csv")

bas_run_assim <- fread("./output/experiment4_routed_discharge.csv")

open_loop <- fread("./output/openloop_q.csv")
swot <- fread("./data/preprocessed/swot.csv")
usgs <- fread("./data/preprocessed/usgs.csv")

# pre_process and merge ---------------------------------------------------

q_assim[, name := factor("q_assim")]
perfect_assim[, name := factor("perfect_assim")]
naive_assim[, name := factor("naive_assim")]

assim_dat <- rbind(q_assim, perfect_assim, naive_assim)

setnames(assim_dat, "V1", "date")
assim_dat_long <- melt(assim_dat, id.vars = c("date", "name"), variable.name = "station", value.name = "discharge")
assim_dat_wide <- dcast(assim_dat_long, date + station ~ name, value.var = "discharge")
setDT(assim_dat_wide)

bas_run_assim <- bas_run_assim[, .(date, station = gauge, br_assim = posterior_cms)]

assim_dat2 <- bas_run_assim[assim_dat_wide, on = .(date, station)]
unique(assim_dat2$station)

open_loop_long <- setDT(melt(open_loop, id.vars = "V1", variable.name = "station", value.name = "open_loop_discharge"))
unique(open_loop_long$station)
setnames(open_loop_long, "V1", "date")
assim_dat3 <- open_loop_long[assim_dat2, on = .(date, station)]

usgs_long <- setDT(melt(usgs, id.vars = "date", variable.name = "station", value.name = "usgs_discharge"))
assim_dat4 <- usgs_long[assim_dat3, on = .(date, station)]

#setnames(swot, "V1", "date")
swot_long <- setDT(melt(swot, id.vars = "date", variable.name = "station", value.name = "swot_discharge"))

merged_all <- swot_long[assim_dat4, on = .(date, station)]
setnames(merged_all, c("swot_discharge", "usgs_discharge", "open_loop_discharge"), 
         c("swot", "usgs", "open_loop"))

summary(merged_all)
merged_all[usgs < 0, usgs := NA]
summary(merged_all)

merged_all <- merged_all[complete.cases(usgs), ]
merged_all <- merged_all[complete.cases(br_assim), ]
unique(merged_all$station)

# calculate the metrics ---------------------------------------------------

model_vars <- c("naive_assim", "q_assim", "open_loop", "perfect_assim", "br_assim")

# Function to compute all metrics for one model using notebook-consistent methods
compute_metrics <- function(obs, sim) {
  list(
    RMSE  = rmse_py(obs, sim),
    NRMSE = rmse_py(obs, sim, relative = TRUE) * 100,
    NSE   = nse_py(obs, sim),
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

round(summary(metrics$q_assim_rBias), 2)
round(summary(metrics$q_assim_KGE), 2)
round(summary(metrics$naive_assim_KGE), 2)
round(summary(metrics$open_loop_KGE), 2)

IQR(metrics$q_assim_NRMSE)
IQR(metrics$q_assim_rBias)

IQR(metrics$naive_assim_NRMSE)
IQR(metrics$naive_assim_rBias)

((IQR(metrics$naive_assim_NRMSE)-IQR(metrics$q_assim_NRMSE))/IQR(metrics$naive_assim_NRMSE))*100

sum(metrics$naive_assim_KGE > metrics$open_loop_KGE, na.rm = TRUE)

# to plot ------------------------------------------------------------------

metrics_long <- as.data.frame(metrics) %>%
  pivot_longer(
    cols = -station, 
    names_to = c("Method", "Metric"),
    names_pattern = "^(.*)_(.*)$",
    values_to = "Value"
  )

setDT(metrics_long)
metrics_long <- metrics_long[, .(station = factor(station), Method = factor(Method), Metric = factor(Metric), Value)]
head(metrics_long)
str(metrics_long)

## plot Naive vs modified LETKF---------------------------------------------

plot_data <- metrics_long[Method %in% c("open_loop", "naive_assim", "q_assim")]
plot_data$Method <- factor(plot_data$Method, levels = c("open_loop", "naive_assim", "q_assim"))

plot_data[Metric == "rBias", Metric := "RBias"]
plot_data[, Facet := fifelse(Metric %in% c("NRMSE", "RBias"), "RMSE & Bias", "KGE & NSE")]

ggplot(plot_data[Metric %in% c("KGE", "NSE", "NRMSE", "RBias")],
       aes(x = Metric, y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), color = "black") +
  labs(x = NULL, y = NULL) +
  coord_cartesian(ylim = c(-2, NA)) +
  facet_wrap(~Facet, scales = "free") +
  scale_fill_manual(
    values = c(
      "open_loop"     = "steelblue",
      "naive_assim"   = "#999999",
      "q_assim"       = "orange",
      "br_assim"      = "#56B4E9",
      "perfect_assim" = "#009E73"
    ),
    labels = c(
      "open_loop"     = "Open-loop",
      "naive_assim"   = "Naive assimilation",
      "q_assim"       = "Modified assimilation",
      "br_assim"      = "Modified assimilation",
      "perfect_assim" = "Perfect assimilation"
    )
  ) + 
  guides(fill = guide_legend(title = NULL)) +
  theme_matplotlib + 
  theme(strip.text = element_blank(), 
        legend.position = "bottom", 
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        legend.text = element_text(size = 11))

ggsave("./fig/14f_boxplot_naive_vs_modfletkf_error_metrics.png",
       width = 9.5, height = 5, units = "in", dpi = 600)


## plot_openloop_modfletkf_perfect_swot ------------------------------------

plot_data <- metrics_long[Method %in% c("open_loop", "q_assim", "perfect_assim")]
plot_data$Method <- factor(plot_data$Method, levels = c("open_loop", "q_assim", "perfect_assim"))

plot_data[Metric == "rBias", Metric := "RBias"]
plot_data[, Facet := fifelse(Metric %in% c("NRMSE", "RBias"), "RMSE & Bias", "KGE & NSE")]

ggplot(plot_data[Metric %in% c("KGE", "NSE", "NRMSE", "RBias")],
       aes(x = Metric, y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), color = "black") +
  labs(x = NULL, y = NULL) +
  coord_cartesian(ylim = c(-2, NA)) +
  facet_wrap(~Facet, scales = "free") +
  scale_fill_manual(
    values = c(
      "open_loop"     = "steelblue",
      "q_assim"       = "orange",
      "perfect_assim" = "#009E73"
    ),
    labels = c(
      "open_loop"     = "Open-loop",
      "q_assim"       = "Modified assimilation",
      "perfect_assim" = "Perfect assimilation"
    )
  ) + 
  guides(fill = guide_legend(title = NULL)) +
  theme_matplotlib +
  theme(strip.text = element_blank(), 
        legend.position = "bottom", 
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        legend.text = element_text(size = 11))

ggsave("./fig/14f_boxplot_openloop_vs_modfletkf_perfect_error_metrics_rev1.png",
       width = 9.5, height = 5.5, units = "in", dpi = 600)


############################################################################################################
