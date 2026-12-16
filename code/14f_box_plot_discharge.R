
library(data.table)
library(ggplot2)
library(tidyr)
library(dplyr)
library(patchwork)

source('src/palettes.R')
source('src/graphics.R')
source('src/themes.R')

library(hydroGOF)
library(reshape2)

###########################

# Notebook-compatible KGE function (using relative variability / gamma component)
notebook_kge <- function(sim, obs) {
  valid <- !is.na(sim) & !is.na(obs)
  if (sum(valid) < 2) return(NA_real_)
  
  s <- sim[valid]
  o <- obs[valid]
  
  if (mean(o) == 0 || sd(o) == 0 || sd(s) == 0) return(NA_real_)
  
  r <- cor(s, o)
  beta <- mean(s) / mean(o)
  gamma <- (sd(s) / mean(s)) / (sd(o) / mean(o))
  
  kge_val <- 1.0 - sqrt((r - 1.0)^2 + (beta - 1.0)^2 + (gamma - 1.0)^2)
  return(kge_val)
}

# Python-consistent NSE function
nse_py <- function(o, m) {
  idx <- !is.na(o) & !is.na(m)
  o <- o[idx]
  m <- m[idx]
  if (length(o) < 2) return(NA_real_)
  
  denom <- sum((o - mean(o))^2)
  num <- sum((o - m)^2)
  if (denom == 0) return(NA_real_)
  
  return(1 - num / denom)
}

# Python-consistent RMSE / relative RMSE function
rmse_py <- function(o, m, relative = FALSE) {
  idx <- !is.na(o) & !is.na(m)
  o <- o[idx]
  m <- m[idx]
  if (length(o) < 2) return(NA_real_)
  
  if (relative) {
    e <- sqrt(mean(((o - m) / mean(o))^2))
  } else {
    e <- sqrt(mean((o - m)^2))
  }
  return(e)
}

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
############################################################################################################





library(data.table)
library(ggplot2)
library(tidyr)
library(dplyr)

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
perfect_assim <- fread("/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation/output/updated/perfect_assimilated_q.csv")
naive_assim <- fread("/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation/output/updated/naive_assimilated_q.csv")

bas_run_assim <- fread("/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation/output/updated/runoff_assim_q_timeseries.csv")

open_loop <- fread("/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation/output/updated/openloop_q.csv")
swot <- fread("/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation/output/swot.csv")
usgs <- fread("/mnt/projects/digeo/dgx/u0145/rajani/projects/swot_assimilation/output/usgs.csv")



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

merged_all[station == "CHARL"]
merged_all[station == "PERU"]

merged_all <- merged_all[complete.cases(usgs), ]
merged_all[is.na(br_assim), ] #PERU and rona have NA's

unique(merged_all$station)
merged_all <- merged_all[complete.cases(br_assim), ]
unique(merged_all$station)


# calculate the metrics ---------------------------------------------------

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

round(summary(metrics$q_assim_rBias), 2)
round(summary(metrics$q_assim_KGE), 2)
round(summary(metrics$naive_assim_KGE), 2)
round(summary(metrics$open_loop_KGE), 2)

# to plot ------------------------------------------------------------------


melt(metrics, id.vars = "station")

# Convert data.table to tibble for easier handling
metrics_long <- as.data.frame(metrics) %>%
  pivot_longer(
    cols = -station,  # Everything except 'station'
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

#order them
levels(plot_data$Method)
plot_data$Method <- factor(plot_data$Method, levels = c("open_loop", "naive_assim", "q_assim"))

# Fix label in data
plot_data[Metric == "rBias", Metric := "RBias"]
plot_data[, Facet := fifelse(Metric %in% c("NRMSE", "RBias"), "RMSE & Bias", "KGE & NSE")]

# Final plot
ggplot(plot_data[Metric %in% c("KGE", "NSE", "NRMSE", "RBias")],
                        aes(x = Metric, y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), color = "black") +
  labs(x = NULL, y = NULL) +
  coord_cartesian(ylim = c(-2, NA)) +
  facet_wrap(~Facet, scales = "free") +
  scale_fill_manual(
    values = c(
      "open_loop"     = "#999999",
      "naive_assim"   = "steelblue",
      "q_assim"       = "#E69F00",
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
  theme_small + 
  theme(strip.text = element_blank(), 
        legend.position = "bottom", 
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        legend.text = element_text(size = 11))


ggsave("./output/updated/paper_fig/14f_boxplot_naive_vs_modfletkf_error_metrics.png",
       width = 8.2, height = 5.5, units = "in", dpi = 600)


## plot_openloop_modfletkf_perfect_swot ------------------------------------

plot_data <- metrics_long[Method %in% c("open_loop", "q_assim", "perfect_assim")]

#order them
levels(plot_data$Method)
plot_data$Method <- factor(plot_data$Method, levels = c("open_loop", "q_assim", "perfect_assim"))

# Fix label in data
plot_data[Metric == "rBias", Metric := "RBias"]
plot_data[, Facet := fifelse(Metric %in% c("NRMSE", "RBias"), "RMSE & Bias", "KGE & NSE")]

# Final plot
ggplot(plot_data[Metric %in% c("KGE", "NSE", "NRMSE", "RBias")],
                        aes(x = Metric, y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), color = "black") +
  labs(x = NULL, y = NULL) +
  coord_cartesian(ylim = c(-2, NA)) +
  facet_wrap(~Facet, scales = "free") +
  scale_fill_manual(
    values = c(
      "open_loop"     = "#999999",
      # "naive_assim"   = "orange4",
      "q_assim"       = "#E69F00",
      # "br_assim"      = "#56B4E9",
      "perfect_assim" = "#009E73"
    ),
    labels = c(
      "open_loop"     = "Open-loop",
      # "naive_assim"   = "Naive assimilation",
      "q_assim"       = "Modified assimilation",
      # "br_assim"      = "Modified assimilation",
      "perfect_assim" = "Perfect assimilation"
    )
  ) + 
  guides(fill = guide_legend(title = NULL)) +
  theme_small +
  theme(strip.text = element_blank(), 
        legend.position = "bottom", 
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        legend.text = element_text(size = 11))


ggsave("./output/updated/paper_fig/14f_boxplot_openloop_vs_modfletkf_perfect_error_metrics_rev1.png",
       width = 8.2, height = 5.5, units = "in", dpi = 600)

#############################################################

ggplot(metrics_long[Metric %in% c("KGE", "NSE") & Method != "naive_assim"],
       aes(x = Metric, y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), color = "black") +
  labs(x = "Metric", y = "Value", fill = "Simulation") +
  coord_cartesian(ylim = c(-2, NA)) +
  scale_fill_manual(values = c(
    "open_loop"      = "#999999",  # Gray
    "q_assim"        = "#E69F00",  # Orange
    "br_assim"       = "#56B4E9",  # Sky Blue
    "perfect_assim"  = "#009E73"   # Bluish Green
  )) +
  theme_small


ggsave("./paper_fig/14f_boxplot_kge_nse_updated.png",
       width = 10.2, height = 5.3, units = "in", dpi = 600)


#order them
levels(metrics_long$Method)
metrics_long$Method <- factor(metrics_long$Method, levels = c(
  "open_loop", "naive_assim", "q_assim", "br_assim","perfect_assim"))

ggplot(metrics_long[!Metric %in% c("RMSE", "NRMSE", "Bias", "Rbias", "rBias")],
       aes(x = Metric, y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), color = "black") +
  labs(x = "Metric", y = "Value") +
  theme_minimal() +
  coord_cartesian(ylim = c(-2, NA)) +
  scale_fill_manual(values = c(
    "open_loop"      = "#999999",  # Gray
    "naive_assim"    = "orange4",  # Gray
    "q_assim"        = "#E69F00",  # Orange
    "br_assim"       = "#56B4E9",  # Sky Blue
    "perfect_assim"  = "#009E73"   # Bluish Green
  )) + 
  theme_small 


ggsave("./fig//14f_boxplot_kge_nse_with_niave_assim.png",
       width = 10.2, height = 5.3, units = "in", dpi = 600)














###NRMSE, and RBias----------------------------
ggplot(metrics_long[Metric %in% c("NRMSE", "rBias")],
       aes(x = Metric, y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), color = "black") +
  labs(x = "Metric", y = "Value", fill = "Simulation") +
  #coord_cartesian(ylim = c(-2, NA)) +
  #scale_fill_brewer(palette = "Set2") + 
  scale_fill_manual(values = c(
    "open_loop"      = "#999999",  # Gray
    "naive_assim"    = "orange4",  # Gray
    "q_assim"        = "#E69F00",  # Orange
    "br_assim"       = "#56B4E9",  # Sky Blue
    "perfect_assim"  = "#009E73"   # Bluish Green
  )) +
  theme_small 

ggsave("./fig/14f_boxplot_nrmse_rbias_updated.png",
       width = 10.2, height = 5.3, units = "in", dpi = 600)

###without naive_assim----------------------------

metrics_long_rmse_bias <- metrics_long[Metric %in% c("NRMSE", "rBias") & Method != "naive_assim"]
metrics_long_rmse_bias[Method == "naive_assim"]
metrics_long_rmse_bias <- droplevels(metrics_long_rmse_bias)

levels(metrics_long_rmse_bias$Method)

metrics_long_rmse_bias$Method <- factor(metrics_long_rmse_bias$Method, levels = c(
  "open_loop", "q_assim", "br_assim","perfect_assim"))

ggplot(metrics_long_rmse_bias,
       aes(x = Metric, y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), color = "black") +
  labs(x = "Metric", y = "Value", fill = "Simulation") +
  #coord_cartesian(ylim = c(-2, NA)) +
  # scale_fill_brewer(palette = "Set2") + 
  scale_fill_manual(values = c(
    "open_loop"      = "#999999",  # Gray
    "q_assim"        = "#E69F00",  # Orange
    "br_assim"       = "#56B4E9",  # Sky Blue
    "perfect_assim"  = "#009E73"   # Bluish Green
  )) + 
  theme_small 

ggsave("./paper_fig/14f_boxplot_nrmse_rbias_updated.png",
       width = 10.2, height = 5.3, units = "in", dpi = 600)


##########################################################################

#RMSE-----------
ggplot(metrics_long[!Metric %in% c("NRMSE", "Bias", "Rbias", "rBias", "KGE", "NSE")][,
                                                                           Method := factor(Method, 
                                                                                            levels = c("open", "assim", "br", "perfect"),
                                                                                            labels = c("open-loop", "assimilation_q", "assimilation_br", "assimilation_perfect_SWOT"))],
       aes(x = Metric, y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), color = "black") +
  labs(x = "Metric", y = "Value", fill = "Simulation") +
  #coord_cartesian(ylim = c(-2, NA)) +
  scale_fill_brewer(palette = "Set2") + 
  theme_small

ggsave("./paper_fig/14e_boxplot_RMSE_updated.png",
       width = 10.2, height = 5.3, units = "in", dpi = 600)
