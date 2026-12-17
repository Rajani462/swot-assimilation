# # Creates project paths ----
# 
# ## packages
# # generic
# library(data.table)
# library(plyr)
# library(dplyr)
# library(lubridate)
# library(parallel)
# 
# # plotting
# library(ggplot2)
# library(ggpubr)
# 
# # geospatial
# library(raster)
# library(ncdf4)
# library(sp)
# library(sf)
# #library(stars)
# 
# # parallel
# library(doParallel)
# 
# 
# 
# ## Paths ----
# 
# # Define the base path for the project
# # base_path <- "/project/pi_kandread_umass_edu/swot-assimilation"
# 
# # Create the main project directory if it doesn't exist
# # if (!dir.exists(base_path)) {
# #   dir.create(base_path, recursive = TRUE)
# # }
# # 
# # # List of subdirectories to create
# # subdirs <- c(
# #   "data/gridmet",
# #   "env",
# #   "env/flake.nix",
# #   "input/forcings/baseline",
# #   "input/forcings/ensemble",
# #   "input/params/baseline",
# #   "input/params/ensemble",
# #   "output/assimilation/both/rout",
# #   "output/assimilation/both/vic",
# #   "output/assimilation/forcing/rout",
# #   "output/assimilation/forcing/vic",
# #   "output/assimilation/param/rout",
# #   "output/assimilation/param/vic",
# #   "output/baseline/rout",
# #   "output/baseline/vic",
# #   "output/openloop/both/rout",
# #   "output/openloop/both/vic",
# #   "output/openloop/forcing/rout",
# #   "output/openloop/forcing/vic",
# #   "output/openloop/param/rout",
# #   "output/openloop/param/vic",
# #   "src"
# # )
# # 
# # # Create each subdirectory
# # for (subdir in subdirs) {
# #   dir.create(file.path(base_path, subdir), recursive = TRUE)
# # }
# # 
# # # Confirm that the directories have been created
# # list.dirs(base_path, recursive = TRUE)
# 
# 
# #functions-----------------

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