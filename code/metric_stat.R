# =========================================================================
# Script: calculate_metrics.R
# Purpose: Calculate metrics for all assimilation experiments, generate a 
#          clean summary table, and save it for the manuscript.
# =========================================================================

library(data.table)
library(hydroGOF)

# -------------------------------------------------------------------------
# 1. Helper Functions
# -------------------------------------------------------------------------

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

# Function to compute all metrics for one model
compute_metrics <- function(obs, sim) {
  list(
    RMSE  = hydroGOF::rmse(sim, obs),
    NRMSE = hydroGOF::rmse(sim, obs) / mean(obs, na.rm = TRUE) * 100,
    NSE   = hydroGOF::NSE(sim, obs),
    KGE   = notebook_kge(sim, obs),
    Bias  = mean(sim - obs, na.rm = TRUE),
    rBias = mean(sim - obs, na.rm = TRUE) / mean(obs, na.rm = TRUE) * 100
  )
}

# -------------------------------------------------------------------------
# 2. Read Data Sets
# -------------------------------------------------------------------------

message("Reading data...")
q_assim       <- fread("./output/assimilated_q.csv")
perfect_assim <- fread("./output/perfect_assimilated_q.csv")
naive_assim   <- fread("./output/naive_assimilated_q.csv")
open_loop     <- fread("./output/openloop_q.csv")
bas_run_assim <- fread("./output/experiment4_routed_discharge.csv")
swot          <- fread("./data/preprocessed/swot.csv")
usgs          <- fread("./data/preprocessed/usgs.csv")

# -------------------------------------------------------------------------
# 3. Pre-process and Merge
# -------------------------------------------------------------------------

message("Merging data...")

# Add identifiers
q_assim[, name := factor("q_assim")]
perfect_assim[, name := factor("perfect_assim")]
naive_assim[, name := factor("naive_assim")]

# Combine assimilation datasets
assim_dat <- rbind(q_assim, perfect_assim, naive_assim)
setnames(assim_dat, "V1", "date")
assim_dat_long <- melt(assim_dat, id.vars = c("date", "name"), variable.name = "station", value.name = "discharge")
assim_dat_wide <- dcast(assim_dat_long, date + station ~ name, value.var = "discharge")
setDT(assim_dat_wide)

# Process runoff assimilation
bas_run_assim <- bas_run_assim[, .(date, station = gauge, br_assim = posterior_cms)]
assim_dat2 <- bas_run_assim[assim_dat_wide, on = .(date, station)]

# Process open loop
open_loop_long <- setDT(melt(open_loop, id.vars = "V1", variable.name = "station", value.name = "open_loop_discharge"))
setnames(open_loop_long, "V1", "date")
assim_dat3 <- open_loop_long[assim_dat2, on = .(date, station)]

# Process USGS
usgs_long <- setDT(melt(usgs, id.vars = "date", variable.name = "station", value.name = "usgs_discharge"))
assim_dat4 <- usgs_long[assim_dat3, on = .(date, station)]

# Process SWOT
swot_long <- setDT(melt(swot, id.vars = "date", variable.name = "station", value.name = "swot_discharge"))

# Final merge
merged_all <- swot_long[assim_dat4, on = .(date, station)]
setnames(merged_all, c("swot_discharge", "usgs_discharge", "open_loop_discharge"), 
         c("swot", "usgs", "open_loop"))

# Clean negative USGS values and drop NAs
merged_all[usgs < 0, usgs := NA]
merged_all <- merged_all[complete.cases(usgs), ]

# -------------------------------------------------------------------------
# 4. Calculate Metrics
# -------------------------------------------------------------------------

message("Calculating metrics...")
model_vars <- c("naive_assim", "q_assim", "open_loop", "perfect_assim", "br_assim")

metrics <- merged_all[, {
  obs <- usgs
  results <- lapply(model_vars, function(mod) {
    compute_metrics(obs, .SD[[mod]])
  })
  named_metrics <- setNames(unlist(results), paste0(rep(model_vars, each = length(results[[1]])), "_", names(results[[1]])))
  as.data.table(as.list(named_metrics))
}, by = station]

# -------------------------------------------------------------------------
# 5. Generate Summary Table
# -------------------------------------------------------------------------

message("Generating summary table...")

# Helper to count improvements
count_improvements <- function(dt, model, metric, direction = "higher") {
  model_col <- paste0(model, "_", metric)
  open_col  <- paste0("open_loop_", metric)
  if (direction == "higher") {
    return(sum(dt[[model_col]] > dt[[open_col]], na.rm = TRUE))
  } else {
    return(sum(dt[[model_col]] < dt[[open_col]], na.rm = TRUE))
  }
}

# Build summary list
summary_list <- list()
for (mod in model_vars) {
  summary_list[[mod]] <- data.table(
    Model        = mod,
    Median_NSE   = round(median(metrics[[paste0(mod, "_NSE")]], na.rm = TRUE), 2),
    Median_KGE   = round(median(metrics[[paste0(mod, "_KGE")]], na.rm = TRUE), 2),
    Median_NRMSE = round(median(metrics[[paste0(mod, "_NRMSE")]], na.rm = TRUE), 2),
    Median_rBias = round(median(metrics[[paste0(mod, "_rBias")]], na.rm = TRUE), 2)
  )
}
summary_dt <- rbindlist(summary_list)

# Add counts for the key models
counts_dt <- data.table(
  Model          = c("q_assim", "naive_assim", "perfect_assim"),
  KGE_Improved   = c(count_improvements(metrics, "q_assim", "KGE"),
                     count_improvements(metrics, "naive_assim", "KGE"),
                     count_improvements(metrics, "perfect_assim", "KGE")),
  NSE_Improved   = c(count_improvements(metrics, "q_assim", "NSE"),
                     count_improvements(metrics, "naive_assim", "NSE"),
                     count_improvements(metrics, "perfect_assim", "NSE")),
  NRMSE_Improved = c(count_improvements(metrics, "q_assim", "NRMSE", "lower"),
                     count_improvements(metrics, "naive_assim", "NRMSE", "lower"),
                     count_improvements(metrics, "perfect_assim", "NRMSE", "lower")),
  rBias_Improved = c(count_improvements(metrics, "q_assim", "rBias", "lower"),
                     count_improvements(metrics, "naive_assim", "rBias", "lower"),
                     count_improvements(metrics, "perfect_assim", "rBias", "lower"))
)

final_table <- merge(summary_dt, counts_dt, by = "Model", all.x = TRUE)

# --- NEW: Custom Row Ordering ---
# Define the exact order we want to see in the final table
row_order <- c("open_loop", "naive_assim", "q_assim", "perfect_assim", "br_assim")
# Reorder the data table based on this list
final_table <- final_table[match(row_order, Model)]
# --------------------------------

# -------------------------------------------------------------------------
# 6. Save and Print
# -------------------------------------------------------------------------

fwrite(final_table, "./output/manuscript_summary_metrics.csv")
message("Saved to ./output/manuscript_summary_metrics.csv")

print(final_table)





#openloop vs modfied_assimilation 
imp_NRMSE_q <- metrics[q_assim_NRMSE < open_loop_NRMSE]
nrow(imp_NRMSE_q)
round(median(imp_NRMSE_q$q_assim_NRMSE), 2)
round(median(imp_NRMSE_q$open_loop_NRMSE), 2)


imp_rBias_q <- metrics[q_assim_rBias < open_loop_rBias]
nrow(imp_rBias_q)
round(median(imp_rBias_q$q_assim_rBias), 2)
round(median(imp_rBias_q$open_loop_rBias), 2)

round(median(decl_KGE_perfect$perfect_assim_KGE), 2)

sum(metrics$q_assim_NRMSE < metrics$open_loop_NRMSE, na.rm = TRUE)

nrow(metrics[q_assim_NRMSE < open_loop_NRMSE])


decl_NSE_perfect <- metrics[perfect_assim_NSE < open_loop_NSE]
round(median(decl_NSE_perfect$perfect_assim_NSE), 2)



# Count improved NRMSE
improved <- metrics[
  !is.na(q_assim_NRMSE) &
    !is.na(open_loop_NRMSE) &
    q_assim_NRMSE < open_loop_NRMSE
]

nrow(improved)


#perfect assimilation vs 
decl_KGE_perfect <- metrics[perfect_assim_KGE < open_loop_KGE]
round(median(decl_KGE_perfect$perfect_assim_KGE), 2)

decl_NSE_perfect <- metrics[perfect_assim_NSE < open_loop_NSE]
round(median(decl_NSE_perfect$perfect_assim_NSE), 2)



####################################################

