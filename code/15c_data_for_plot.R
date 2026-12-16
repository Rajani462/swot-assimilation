source('src/palettes.R')
source('src/graphics.R')
source('src/themes.R')

library(data.table)
library(dplyr)
library(ggplot2)
library(hydroGOF)
library(reshape2)

##################################

# read the datasets -------------------------------------------------------


# read data sets ----------------------------------------------------------

q_assim <- fread("./output/assimilated_q.csv")
open_loop <- fread("./output/openloop_q.csv")

swot <- fread("./data/preprocessed/swot.csv")
usgs <- fread("./data/preprocessed/usgs.csv")

# pre_process and merge ---------------------------------------------------


swot <- fread("./data/preprocessed/swot.csv")
usgs <- fread("./data/preprocessed/usgs.csv")

# pre_process and merge ---------------------------------------------------
usgs


usgs_long <- setDT(melt(usgs, id.vars = "date", variable.name = "station", value.name = "usgs_discharge"))
usgs_long[usgs_discharge < 0]
usgs_long <-usgs_long[usgs_discharge > 0]

swot_long <- setDT(melt(swot, id.vars = "date", variable.name = "station", value.name = "swot_discharge"))
swot_long_clean <- swot_long[!is.na(swot_discharge)]


swot_usgs <- usgs_long[swot_long_clean, on = .(date, station)]

swot_usgs[, ARE := abs((swot_discharge - usgs_discharge) / usgs_discharge) * 100]


## Absolute Relative Error Difference (Openloop - Assimilated)-----------------------------------------

setnames(q_assim, "V1", "date")
# Convert all station columns to numeric
station_cols <- setdiff(names(q_assim), "date")
q_assim[, (station_cols) := lapply(.SD, as.numeric), .SDcols = station_cols]
q_assim_long <- melt(q_assim, id.vars = "date", variable.name = "station", value.name = "discharge")

setnames(open_loop, "V1", "date")
open_loop_long <- melt(open_loop, 
                       id.vars = "date", 
                       variable.name = "station", 
                       value.name = "open_loop_discharge")
setDT(q_assim_long)
setDT(open_loop_long)

assim_openloop <- q_assim_long[open_loop_long, on = .(date, station)]                   
assim_open_usgs <- usgs_long[assim_openloop, on = .(date, station)]
setnames(assim_open_usgs, "discharge", "q_assim_discharge")


# Clean first (important)
assim_open_usgs <- assim_open_usgs[
  !is.na(usgs_discharge) &
  !is.na(q_assim_discharge) &
  !is.na(open_loop_discharge) &
  usgs_discharge != 0
]

# Compute ARE for open-loop
assim_open_usgs[, ARE_open :=
  abs((open_loop_discharge - usgs_discharge) / usgs_discharge) * 100
]

# Compute ARE for assimilated
assim_open_usgs[, ARE_assim :=
  abs((q_assim_discharge - usgs_discharge) / usgs_discharge) * 100
]

# Y-axis (improvement)
assim_open_usgs[, Y :=
  ARE_open - ARE_assim
]

summary(assim_open_usgs$Y)


final_dt <- merge(
  swot_usgs[, .(date, station, ARE)],
  assim_open_usgs[, .(date, station, Y)],
  by = c("date", "station")
)


options(scipen = 999)
summary(final_dt)

# plot-------------

ggplot(final_dt, aes(x = ARE, y = Y)) +
  geom_point(aes(color = Y > 0), size = 1.5, alpha = 0.8) + 
  lims(x = c(0, 1000)) + 
  lims(y = c(-50, 350)) + 
  scale_color_manual(
    values = c("TRUE" = "steelblue", "FALSE" = "red3"), # Swapped colors
    labels = c("Negative", "Positive")                 # Swapped labels
  ) +
  # scale_color_manual(
  #   values = c("FALSE" = "red3", "TRUE" = "steelblue"),
  #   labels = c("Negative", "Positive")
  # ) + 
  labs(
    x = "SWOT Absolute Relative Error (%)", 
    y = "Absolute Relative Error Difference (Openloop - Assimilated)"
  ) + 
  theme_matplotlib + 
  theme(
    legend.title = element_blank(), 
    legend.text = element_text(size = 10),
    legend.position = c(0.85, 0.88),         # Moves legend to the upper-right inside space
    legend.background = element_blank(),     # Ensures no background box
    legend.box.background = element_blank(), # Ensures no outer border frame
    panel.grid.major = element_blank(),      # Removes interior grid lines completely
    panel.grid.minor = element_blank(),      # Removes minor grid lines
    axis.title.x = element_text(size = 10), 
    axis.title.y = element_text(size = 10), 
    axis.text.x = element_text(size = 9), 
    axis.text.y = element_text(size = 9)
  )

ggplot(final_dt, aes(x = ARE, y = Y)) +
  geom_point(aes(color = Y > 0), size = 1.0, alpha = 0.8) +
  lims(x = c(0, 3500)) +
  lims(y = c(-70, 510)) +
  scale_color_manual(
    values = c("TRUE" = "steelblue", "FALSE" = "red3"),
    breaks = c("TRUE", "FALSE"),
    labels = c("Positive", "Negative")
  ) + 
  # Horizontal reference line at Y = 0 (no change)
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.4) +
  
  # Vertical reference line at ARE = 100 (low-error region boundary)
  geom_vline(xintercept = 100, linetype = "dotted", color = "gray30", linewidth = 0.4) +
  
  # Optional: shaded band highlighting the low-error region
  annotate("rect", xmin = 0, xmax = 100, ymin = -Inf, ymax = Inf,
           alpha = 0.04, fill = "gray50") + 
  labs(
    x = "SWOT Absolute Relative Error (%)",
    y = "Absolute Relative Error Difference (Openloop - Assimilated)"
  ) +
  theme_matplotlib +
  theme(
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    legend.position = c(0.90, 0.94),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    axis.text.x = element_text(size = 9),
    axis.text.y = element_text(size = 9)
  )

ggsave("./fig/15c_swot_error_vs_assimil_rev1.png",
       width = 6.5, height = 5.5, units = "in", dpi = 300)


library(ggplot2)

# Note: Make sure to define your labels for the color scale properly
# I've used the "Performance" column we created earlier.

final_dt[, Performance := ifelse(Y > 0, "Positive", "Negative")]

p_full <- ggplot(final_dt, aes(x = ARE, y = Y)) +
  annotate("rect", xmin = 0.1, xmax = 100, ymin = -Inf, ymax = Inf,
           alpha = 0.05, fill = "gray50") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.5) +
  # geom_vline(xintercept = 100, linetype = "dotted", color = "gray30", linewidth = 0.5) +
  geom_point(aes(color = Performance), size = 1.0, alpha = 0.7) +
  scale_x_log10(
    breaks = c(1, 10, 100, 1000, 10000),
    labels = c("1", "10", "100", "1,000", "10,000"),
    limits = c(0.5, 25000)                      # match your data max
  ) +
  # scale_y_continuous(limits = c(-110, 510)) +  # NO log, just expand limits
  scale_y_continuous(
    limits = c(-110, 510),
    breaks = seq(-100, 500, by = 100)
  ) + 
  scale_color_manual(
    values = c("Positive" = "steelblue", "Negative" = "red3")
  ) + 
  # Add a small text label for the zero line
  annotate("text", x = 1.5, y = 10, label = "No change", 
           hjust = 1, size = 3.5, color = "gray40") + 
  labs(
    x = "SWOT Absolute Relative Error (%) [Log Scale]",
    y = "Error Difference (Percentage Points)\n(Openloop − Assimilated)"
  )+ 
  theme_matplotlib +
  theme(
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    legend.position = c(0.90, 0.94),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    axis.text.x = element_text(size = 9),
    axis.text.y = element_text(size = 9)
  )

p_full

ggsave("./fig/15c_swot_error_vs_assimil_LOG.png",
       plot = p_full, width = 6.5, height = 5.5, units = "in", dpi = 300)

# Save it
ggsave("./fig/15c_swot_error_vs_assimil_LOG.png",
       plot = p_log,
       width = 6.5, height = 5.5, units = "in", dpi = 300)




library(data.table)

# Ensure we have the performance flag
final_dt[, Performance := ifelse(Y > 0, "Positive", "Negative")]

# 1. The overall split (The reviewer asked for counts, not just %)
print(final_dt[, .N, by = Performance])

# 2. How many degradations happen at LOW error (<100%) vs HIGH error (>250%)?
degradations <- final_dt[Y < 0]
cat("Total degradations:", nrow(degradations), "\n")
cat("Degradations at ARE < 100%:", degradations[ARE < 100, .N], "\n")
cat("Degradations at ARE > 250%:", degradations[ARE > 250, .N], "\n")
cat("Degradations between 100-250%:", degradations[ARE >= 100 & ARE <= 250, .N], "\n")

# 3. What percentage of ALL low-error cases degrade?
cat("Total station-days at ARE < 100%:", final_dt[ARE < 100, .N], "\n")
cat("Share of low-error cases that degrade:", round(100 * degradations[ARE < 100, .N] / final_dt[ARE < 100, .N], 1), "%\n")

# 4. The bin table (The reviewer's exact request)
bins <- c(0, 50, 100, 250, 500, Inf)
labels <- c("<50%", "50-100%", "100-250%", "250-500%", ">500%")
final_dt[, swot_err_bin := cut(ARE, breaks = bins, labels = labels, right = FALSE)]

err_table <- final_dt[, .(
  n = .N,
  stations = uniqueN(station),
  pct_improved = round(100 * mean(Y > 0), 1),
  median_improvement_pp = round(median(Y), 1)
), by = swot_err_bin][order(swot_err_bin)]

print(err_table)

# 5. Station-level clustering (The reviewer's pseudo-replication concern)
station_summary <- final_dt[, .(
  median_Y = median(Y),
  pct_improved = mean(Y > 0),
  median_ARE = median(ARE),
  n = .N
), by = station]

# Correlation between station median error and station improvement
cat("Spearman correlation (Station Median ARE vs Station Median Y):\n")
print(cor(station_summary$median_ARE, station_summary$median_Y, method = "spearman"))


# We need ARE_open in final_dt. 
# If you don't have it, merge it back from assim_open_usgs:
# final_dt <- merge(final_dt, assim_open_usgs[, .(date, station, ARE_open)], by = c("date", "station"))

library(data.table)

# 1. Merge ARE_open back into final_dt
final_dt <- merge(
  final_dt,
  assim_open_usgs[, .(date, station, ARE_open)],
  by = c("date", "station"),
  all.x = TRUE
)

# 2. Re-run the Win/Loss comparison
final_dt[, Outcome := ifelse(Y > 0, "Win", "Loss")]

print(final_dt[, .(
  median_open_loop_error = median(ARE_open, na.rm = TRUE),
  median_assim_error     = median(ARE_open - Y, na.rm = TRUE),
  count                  = .N
), by = Outcome])

# 3. The specific low-error subset (the 324 cases at ARE < 100)
low_err <- final_dt[ARE < 100]
print(low_err[, .(
  median_open_loop_error = median(ARE_open, na.rm = TRUE),
  median_swot_error      = median(ARE),
  count                  = .N
), by = Outcome])

# 4. Station-level correlation
station_check <- final_dt[, .(
  median_open_loop_error = median(ARE_open, na.rm = TRUE),
  median_Y               = median(Y)
), by = station]

cat("Spearman correlation (Station Median Open-Loop Error vs Median Improvement):\n")
print(cor(station_check$median_open_loop_error, station_check$median_Y, method = "spearman"))










summary(assim_open_usgs$Y)
summary(final_dt)
##################################################################


# ==============================================================================
# 1. SETUP & LIBRARIES
# ==============================================================================

source('src/palettes.R')
source('src/graphics.R')
source('src/themes.R')

library(data.table)
library(dplyr)
library(ggplot2)
library(hydroGOF)
library(reshape2)

# ==============================================================================
# 2. READ DATA
# ==============================================================================

q_assim   <- fread("./output/assimilated_q.csv")
open_loop <- fread("./output/openloop_q.csv")
swot      <- fread("./data/preprocessed/swot.csv")
usgs      <- fread("./data/preprocessed/usgs.csv")

# ==============================================================================
# 3. PRE-PROCESS: RESHAPE & CLEAN
# ==============================================================================

# --- USGS ---
usgs_long <- setDT(melt(usgs, id.vars = "date", 
                        variable.name = "station", 
                        value.name = "usgs_discharge"))
usgs_long <- usgs_long[usgs_discharge > 0]  # Remove negative/zero flows

# --- SWOT ---
swot_long <- setDT(melt(swot, id.vars = "date", 
                        variable.name = "station", 
                        value.name = "swot_discharge"))
swot_long_clean <- swot_long[!is.na(swot_discharge)]

# --- Merge SWOT with USGS to compute SWOT ARE ---
swot_usgs <- usgs_long[swot_long_clean, on = .(date, station)]
swot_usgs[, ARE := abs((swot_discharge - usgs_discharge) / usgs_discharge) * 100]

# ==============================================================================
# 4. PRE-PROCESS: ASSIMILATION & OPEN-LOOP
# ==============================================================================

# --- Assimilated ---
setnames(q_assim, "V1", "date")
station_cols <- setdiff(names(q_assim), "date")
q_assim[, (station_cols) := lapply(.SD, as.numeric), .SDcols = station_cols]
q_assim_long <- melt(q_assim, id.vars = "date", 
                     variable.name = "station", 
                     value.name = "discharge")
setDT(q_assim_long)

# --- Open-Loop ---
setnames(open_loop, "V1", "date")
open_loop_long <- melt(open_loop, id.vars = "date", 
                       variable.name = "station", 
                       value.name = "open_loop_discharge")
setDT(open_loop_long)

# --- Merge Assim + OpenLoop + USGS ---
assim_openloop   <- q_assim_long[open_loop_long, on = .(date, station)]
assim_open_usgs  <- usgs_long[assim_openloop, on = .(date, station)]
setnames(assim_open_usgs, "discharge", "q_assim_discharge")

# --- Clean NAs and Zero-flow divisions ---
assim_open_usgs <- assim_open_usgs[
  !is.na(usgs_discharge) &
    !is.na(q_assim_discharge) &
    !is.na(open_loop_discharge) &
    usgs_discharge != 0
]

# --- Compute ARE for Open-Loop and Assimilated ---
assim_open_usgs[, ARE_open  := abs((open_loop_discharge - usgs_discharge) / usgs_discharge) * 100]
assim_open_usgs[, ARE_assim := abs((q_assim_discharge  - usgs_discharge) / usgs_discharge) * 100]

# --- Y = Improvement (Positive = better, Negative = worse) ---
assim_open_usgs[, Y := ARE_open - ARE_assim]

# ==============================================================================
# 5. FINAL MERGE (SWOT ARE + ASSIM IMPROVEMENT)
# ==============================================================================

final_dt <- merge(
  swot_usgs[,       .(date, station, ARE)],
  assim_open_usgs[, .(date, station, Y)],
  by = c("date", "station")
)

# --- Add explicit Performance category for clean plotting ---
final_dt[, Performance := ifelse(Y > 0, "Positive", "Negative")]

# ==============================================================================
# 6. DIAGNOSTICS (Run this to check your data)
# ==============================================================================

message("=== Y Summary (Pre-Merge) ===")
print(summary(assim_open_usgs$Y))

message("=== final_dt Summary ===")
print(summary(final_dt))

message("=== Data Clipping Check ===")
n_out_x <- nrow(final_dt[ARE > 1000 | ARE < 0])
n_out_y <- nrow(final_dt[Y > 350 | Y < -50])
message(sprintf("Points outside x-axis [0, 1000]: %d", n_out_x))
message(sprintf("Points outside y-axis [-50, 350]: %d", n_out_y))
message("Note: These points will be zoomed out (coord_cartesian), not dropped.")

# ==============================================================================
# 7. PLOT
# ==============================================================================

p <- ggplot(final_dt, aes(x = ARE, y = Y)) +
  geom_point(aes(color = Performance), size = 1.4, alpha = 0.8) +
  
  # Use coord_cartesian to ZOOM (preserves data, unlike lims())
  coord_cartesian(xlim = c(0, 1000), ylim = c(-50, 350)) +
  
  # Explicit color mapping (no more boolean swaps!)
  scale_color_manual(
    values = c("Positive" = "steelblue", "Negative" = "red3"),
    breaks = c("Positive", "Negative")
  ) +
  
  labs(
    x = "SWOT Absolute Relative Error (%)",
    y = "Absolute Relative Error Difference\n(Open-loop − Assimilated)"
  ) +
  
  theme_matplotlib +
  theme(
    legend.title       = element_blank(),
    legend.text        = element_text(size = 10),
    legend.position    = c(0.90, 0.94),
    legend.background  = element_blank(),
    legend.box.background = element_blank(),
    panel.grid.major   = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.title.x       = element_text(size = 10),
    axis.title.y       = element_text(size = 10),
    axis.text.x        = element_text(size = 9),
    axis.text.y        = element_text(size = 9)
  )

# ==============================================================================
# 8. SAVE
# ==============================================================================

ggsave("./fig/15c_swot_error_vs_assimil_rev1.png",
       plot   = p,
       width  = 6.5, height = 5.5, units = "in", dpi = 300)

message("Plot saved successfully.")

table(final_dt$Performance)



# How many unique dates in the assimilation output?
uniqueN(assim_open_usgs$date)      # e.g., 21 (one per SWOT overpass)
uniqueN(assim_open_usgs$station)   # e.g., 16 stations
# If uniqueN(date) * uniqueN(station) ≈ 540, the assimilation was run only on SWOT dates.


# Sanity check: are the counts consistent with Y's sign?
table(final_dt$Y > 0)
# Should match table(final_dt$Performance)

# Which rows are ambiguous?
final_dt[Y == 0 | is.na(Y), .(date, station, ARE, Y, Performance)]

# How many rows were in assim_open_usgs BEFORE merging with SWOT?
nrow(assim_open_usgs)          # e.g., 19,764
nrow(final_dt)                 # 540

# How many SWOT rows were available?
nrow(swot_usgs)                # e.g., 600

# What dates survived the merge?
table(final_dt$date) |> head()

# Is the merge only keeping SWOT dates?
anti_join(
  assim_open_usgs[, .(date, station, Y)],
  swot_usgs[, .(date, station)],
  by = c("date", "station")
) |> nrow()   # How many assim rows have NO SWOT match?


# SWOT stations not in assimilation
setdiff(unique(swot_usgs$station), unique(assim_open_usgs$station))

# SWOT dates not in assimilation
setdiff(unique(swot_usgs$date), unique(assim_open_usgs$date))

# SWOT rows that didn't match (the 272 that dropped)
anti_join(
  swot_usgs[, .(date, station)],
  assim_open_usgs[, .(date, station)],
  by = c("date", "station")
) |> nrow()



#extras================================================================



# Figure 10 (v2) - uses ONLY the datasets your script already loads. NOT TESTED IN R (not available where this
# was written): if it errors, send the message.
#
# HOW TO USE: in your script keep everything down to and including `assim_open_usgs[, Y := ARE_open - ARE_assim]`.
# Then replace everything from `final_dt <- merge(...)` to the end with this file.
#
# What changes compared with your current script
#   1. lims() is gone: it silently DELETES every point with ARE > 1000 or Y outside [-50, 350].
#   2. Each SWOT observation is flagged as assimilated or rejected by the factor-of-5 screen
#      (same rule as the filter, recomputed from swot and open-loop discharge you already have).
#   3. A binned summary (share improved, median change per error bin) and a bar plot are added.

library(data.table)
library(ggplot2)
library(scales)

# ---- 1. merge, now also keeping SWOT and open-loop discharge ------------------------------
final_dt <- merge(
  swot_usgs[, .(date, station, ARE, swot_discharge)],
  assim_open_usgs[, .(date, station, Y, open_loop_discharge)],
  by = c("date", "station")
)

final_dt[usgs_discharge <= 0, .N]

# The filter rejects an observation when |log(SWOT / open-loop ensemble mean)| >= log(5)
final_dt[, assimilated := abs(log(pmax(swot_discharge, 0.01) /
                                    pmax(open_loop_discharge, 0.01))) < log(5)]

cat("\nSWOT observations in figure:", nrow(final_dt),
    "| assimilated:", sum(final_dt$assimilated),
    "| rejected by screen:", sum(!final_dt$assimilated), "\n")
# Cross-check against the Python run: expected 567 observations, 486 assimilated, 81 rejected.
cat("Hidden by the OLD axis limits:",
    sum(final_dt$ARE > 1000 | final_dt$Y < -50 | final_dt$Y > 350),
    "(of which Y < -50:", sum(final_dt$Y < -50), ")\n")
print(final_dt[, as.list(summary(Y)), by = assimilated])

# ---- 2. binned summary (assimilated observations only) ------------------------------------
final_dt[, ARE_bin := cut(ARE, c(0, 25, 50, 100, 200, 400, Inf), right = FALSE)]
bin_tab <- final_dt[assimilated == TRUE, .(
  n            = .N,
  pct_improved = 100 * mean(Y > 0),
  median_Y     = median(Y),
  q25_Y        = quantile(Y, 0.25),
  q75_Y        = quantile(Y, 0.75)
), by = ARE_bin][order(ARE_bin)]
print(bin_tab)
fwrite(bin_tab, "./output/swot_error_binned_R.csv")

# ---- 3. scatter: all points kept, symmetric-log axes --------------------------------------
p_scatter <- ggplot(final_dt, aes(x = ARE, y = Y)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_point(aes(colour = Y > 0, shape = assimilated), size = 1.5, alpha = 0.8) +
  scale_x_continuous(trans = pseudo_log_trans(sigma = 10),
                     breaks = c(0, 10, 25, 50, 100, 250, 500, 1000, 3000)) +
  scale_y_continuous(trans = pseudo_log_trans(sigma = 10),
                     breaks = c(-500, -100, -25, 0, 25, 100, 500, 2000)) +
  scale_colour_manual(values = c("TRUE" = "steelblue", "FALSE" = "red3"),
                      breaks = c("TRUE", "FALSE"), labels = c("Improved", "Degraded"), name = NULL) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     breaks = c("TRUE", "FALSE"),
                     labels = c("Assimilated", "Rejected by screen"), name = NULL) +
  labs(x = "SWOT absolute relative error (%)",
       y = "Open-loop minus assimilated absolute relative error (percentage points)") +
  theme_matplotlib +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        legend.background = element_blank(), legend.box.background = element_blank(),
        axis.title.x = element_text(size = 10), axis.title.y = element_text(size = 10),
        axis.text.x = element_text(size = 9), axis.text.y = element_text(size = 9))
ggsave("./fig/15c_swot_error_vs_assimil_rev2_scatter.png", p_scatter,
       width = 6.5, height = 5.5, units = "in", dpi = 300)

# ---- 4. share improved by error bin -------------------------------------------------------
p_bins <- ggplot(bin_tab, aes(x = ARE_bin, y = pct_improved)) +
  geom_col(fill = "steelblue", colour = "black", width = 0.7) +
  geom_text(aes(label = paste0("n=", n)), vjust = -0.4, size = 3) +
  geom_hline(yintercept = 50, linetype = 3) +
  coord_cartesian(ylim = c(0, 105)) +
  labs(x = "SWOT absolute relative error (%)", y = "Assimilated observations improved (%)") +
  theme_matplotlib +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
ggsave("./fig/15c_swot_error_vs_assimil_rev2_bins.png", p_bins,
       width = 6.5, height = 4, units = "in", dpi = 300)


final_dt[, .(n = .N, pct_improved = 100 * mean(Y > 0)), by = assimilated]
cat("all days:", 100 * mean(assim_open_usgs$Y > 0), "%\n")


# days where the analysis actually changed the estimate
chg <- assim_open_usgs[abs(Y) > 1e-9]
cat("changed days:", nrow(chg), "of", nrow(assim_open_usgs),
    "| improved:", 100 * mean(chg$Y > 0), "%\n")

# observation days vs other days (only days where the analysis changed)
key_obs <- swot_usgs[, paste(station, date)]
assim_open_usgs[, swot_day := paste(station, date) %in% key_obs]
print(assim_open_usgs[abs(Y) > 1e-9,
                      .(n = .N, pct_improved = 100 * mean(Y > 0), median_Y = median(Y)), by = swot_day])

# assimilated vs rejected (342 of 477 and 47 of 76 improved)
prop.test(c(342, 47), c(477, 76))



a <- final_dt[assimilated == TRUE]
cor.test(a$ARE, a$Y, method = "spearman", exact = FALSE)
summary(glm(I(Y > 0) ~ log1p(ARE), family = binomial, data = a))



final_dt <- merge(
  swot_usgs[, .(date, station, ARE, swot_discharge, usgs_discharge)],
  assim_open_usgs[, .(date, station, Y, open_loop_discharge, q_assim_discharge)],
  by = c("date", "station"))
final_dt[, assimilated := abs(log(pmax(swot_discharge, 0.01) / pmax(open_loop_discharge, 0.01))) < log(5)]

a <- final_dt[assimilated == TRUE]
a[, ARE_open := 100 * abs(open_loop_discharge - usgs_discharge) / usgs_discharge]

# 1. partial rank correlation, controlling for flow level and open-loop error
res <- function(v) resid(lm(rank(v) ~ rank(usgs_discharge) + rank(ARE_open), data = a))
cor.test(res(a$ARE), res(a$Y), method = "spearman", exact = FALSE)

# 2. same question in log space (no division by USGS)

final_dt[usgs_discharge <= 0, .N]

a[, xlog := abs(log(swot_discharge / usgs_discharge))]
a[, ylog := abs(log(open_loop_discharge / usgs_discharge)) - abs(log(q_assim_discharge / usgs_discharge))]
cor.test(a$xlog, a$ylog, method = "spearman", exact = FALSE)

# 3. reach-level bootstrap (observations within a reach are not independent)
set.seed(1); st <- unique(a$station)
b <- replicate(1000, { d <- rbindlist(lapply(sample(st, replace = TRUE), function(s) a[station == s]))
cor(d$ARE, d$Y, method = "spearman") })
quantile(b, c(0.025, 0.975))


pc <- function(d) { r <- function(v) resid(lm(rank(v) ~ rank(usgs_discharge) + rank(ARE_open), data = d))
cor(r(d$ARE), r(d$Y), method = "spearman") }
set.seed(1)
b2 <- replicate(1000, pc(rbindlist(lapply(sample(st, replace = TRUE), function(s) a[station == s]))))
quantile(b2, c(0.025, 0.975))






##############################################################################################
#############################################################################################

# ==============================================================================
# 0. SETUP & LIBRARIES
# ==============================================================================
library(data.table)
library(ggplot2)
library(scales)
library(patchwork)

# Ensure your palettes and themes are loaded
# source('src/palettes.R')
# source('src/graphics.R')
# source('src/themes.R')

# ==============================================================================
# 1. LOAD AND PREP DATA (Same as before)
# ==============================================================================
q_assim   <- fread("./output/assimilated_q.csv")
open_loop <- fread("./output/openloop_q.csv")
swot      <- fread("./data/preprocessed/swot.csv")
usgs      <- fread("./data/preprocessed/usgs.csv")

usgs_long <- melt(usgs, id.vars = "date", variable.name = "station", value.name = "usgs_discharge")
usgs_long <- usgs_long[usgs_discharge > 0]

swot_long <- melt(swot, id.vars = "date", variable.name = "station", value.name = "swot_discharge")
swot_long_clean <- swot_long[!is.na(swot_discharge)]

if ("V1" %in% names(q_assim)) setnames(q_assim, "V1", "date")
station_cols <- setdiff(names(q_assim), "date")
q_assim[, (station_cols) := lapply(.SD, as.numeric), .SDcols = station_cols]
q_assim_long <- melt(q_assim, id.vars = "date", variable.name = "station", value.name = "discharge")

if ("V1" %in% names(open_loop)) setnames(open_loop, "V1", "date")
open_loop_long <- melt(open_loop, id.vars = "date", variable.name = "station", value.name = "open_loop_discharge")

assim_openloop  <- q_assim_long[open_loop_long, on = .(date, station)]
assim_open_usgs <- usgs_long[assim_openloop, on = .(date, station)]
setnames(assim_open_usgs, "discharge", "q_assim_discharge")

assim_open_usgs <- assim_open_usgs[
  !is.na(usgs_discharge) & !is.na(q_assim_discharge) & 
    !is.na(open_loop_discharge) & usgs_discharge != 0
]

assim_open_usgs[, ARE_open  := abs((open_loop_discharge - usgs_discharge) / usgs_discharge) * 100]
assim_open_usgs[, ARE_assim := abs((q_assim_discharge  - usgs_discharge) / usgs_discharge) * 100]
assim_open_usgs[, Y := ARE_open - ARE_assim]

swot_usgs <- usgs_long[swot_long_clean, on = .(date, station)]
swot_usgs[, ARE := abs((swot_discharge - usgs_discharge) / usgs_discharge) * 100]

final_dt <- merge(
  swot_usgs[, .(date, station, ARE, swot_discharge)],
  assim_open_usgs[, .(date, station, Y, open_loop_discharge, q_assim_discharge, ARE_open)],
  by = c("date", "station")
)

final_dt[, assimilated := abs(log(pmax(swot_discharge, 0.01) / pmax(open_loop_discharge, 0.01))) < log(5)]
final_dt[, Status := ifelse(assimilated, "Assimilated", "Rejected by screen")]
final_dt[, Outcome := ifelse(Y > 0, "Improved", "Degraded")]

# ==============================================================================
# 2. HARD-CODE THE PYTHON BIN CONFIDENCE INTERVALS
# ==============================================================================
# These are taken directly from your Python output to ensure perfect alignment
bin_ci <- data.table(
  bin = factor(c("[0,25)", "[25,50)", "[50,100)", "[100,200)", "[200,400)", "[400,Inf)"),
               levels = c("[0,25)", "[25,50)", "[50,100)", "[100,200)", "[200,400)", "[400,Inf)")),
  n = c(82, 94, 110, 97, 42, 39),
  pct_improved = c(62.2, 63.8, 72.7, 83.5, 66.7, 76.9),
  wilson_lo = c(51.4, 53.8, 63.7, 74.9, 51.6, 61.7),
  wilson_hi = c(71.9, 72.8, 80.2, 89.6, 79.0, 87.4)
)

# ==============================================================================
# 3. PLOT 10a: SCATTER (Symmetric Log)
# ==============================================================================
p_scatter <- ggplot(final_dt, aes(x = ARE, y = Y)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey50") +
  geom_point(aes(colour = Outcome, shape = Status), size = 1.8, alpha = 0.8) +
  scale_x_continuous(
    trans = pseudo_log_trans(sigma = 10),
    breaks = c(0, 10, 25, 50, 100, 250, 500, 1000, 3000, 10000)
  ) +
  scale_y_continuous(
    trans = pseudo_log_trans(sigma = 10),
    breaks = c(-500, -100, -25, 0, 25, 100, 500, 2000)
  ) +
  scale_colour_manual(values = c("Improved" = "steelblue", "Degraded" = "red3")) +
  scale_shape_manual(values = c("Assimilated" = 16, "Rejected by screen" = 1)) +
  labs(
    x = "SWOT absolute relative error (%) [Symmetric log scale]",
    y = "Open-loop minus assimilated absolute relative error\n(percentage points)"
  ) +
  # Add the non-circular test annotation
  annotate("text", x = 0.5, y = 1500,
           label = "Partial Spearman (flow-normalized log errors):\nOpen-loop error: ρ = 0.60 (0.50–0.69)\nSWOT error: ρ = 0.30 (0.20–0.40)\nΔρ = 0.30 (0.17–0.44)",
           hjust = 0, size = 3, colour = "grey30") + 
  # annotate("text", x = 0.5, y = 1500, 
  #          label = "Partial Spearman (log scale):\nOpen-loop error: ρ = 0.60 (0.50–0.69)\nSWOT error: ρ = 0.30 (0.20–0.40)",
  #          hjust = 0, size = 3, colour = "grey30") +
  theme_matplotlib +
  theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    legend.title = element_blank(),
    legend.position = "none", # Turned off here, handled by patchwork
    axis.title.x = element_text(size = 10), 
    axis.title.y = element_text(size = 10),
    axis.text.x = element_text(size = 9), 
    axis.text.y = element_text(size = 9)
  )

# ==============================================================================
# 4. PLOT 10b: BINNED BAR CHART (with Wilson CIs)
# ==============================================================================
p_bins <- ggplot(bin_ci, aes(x = bin, y = pct_improved)) +
  geom_col(fill = "steelblue", colour = "black", width = 0.7) +
  # Add the confidence intervals
  geom_errorbar(aes(ymin = wilson_lo, ymax = wilson_hi), width = 0.2, linewidth = 0.5) +
  #geom_text(aes(label = paste0("n=", n)), vjust = -1.5, size = 3) +
  geom_text(aes(label = paste0("n=", n)), vjust = -2.9, size = 3) +
  geom_hline(yintercept = 50, linetype = 3) +
  coord_cartesian(ylim = c(0, 105)) +
  labs(
    x = "SWOT absolute relative error (%)", 
    y = "Assimilated observations improved (%)\n(95% CI)"
  ) +
  theme_matplotlib +
  theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    legend.position = "none",
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    axis.text.x = element_text(size = 9),
    axis.text.y = element_text(size = 9)
  )

# ==============================================================================
# 5. COMBINE AND ADD LEGEND
# ==============================================================================
# ==============================================================================
# COMBINE WITH PATCHWORK (Fixed Legend)
# ==============================================================================
library(patchwork)

p_combined <- (p_scatter / p_bins) + 
  plot_layout(heights = c(1.8, 1)) + 
  plot_annotation(tag_levels = 'a', tag_prefix = '(') &
  theme(
    # We must use '&' to apply this to the whole canvas, not just the top plot
    legend.position = "inside",
    legend.position.inside = c(0.67, 0.98), # Moved slightly left (0.80) to give text room
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = "white", color = NA),
    legend.box.background = element_blank(),
    # Ensure both the color and shape legends are drawn
    legend.title = element_blank(),
    legend.text = element_text(size = 10)
  )


# ==============================================================================
# 6. SAVE
# ==============================================================================
ggsave("./fig/15c_fig10_final.png", p_combined,
       width = 6.5, height = 7.5, units = "in", dpi = 300)

cat("\nFinal combined figure saved to ./fig/15c_fig10_final.png\n")




##############################################################################################
##############################################################################################


library(data.table)

# 1. Use the normalized errors (or just the existing errors if you prefer)
# The reviewer suggests normalizing by station mean flow to avoid low-flow dominance
usgs_mean <- usgs_long[, .(mean_flow = mean(usgs_discharge, na.rm=TRUE)), by = station]
final_dt <- merge(final_dt, usgs_mean, by = "station")

# Normalize errors by mean flow
final_dt[, e_ol_norm := abs(open_loop_discharge - usgs_discharge) / mean_flow]
final_dt[, e_an_norm := abs(q_assim_discharge - usgs_discharge) / mean_flow]
final_dt[, e_swot_norm := abs(swot_discharge - usgs_discharge) / mean_flow]

# 2. Partial correlation (only assimilated observations)
a <- final_dt[assimilated == TRUE & e_ol_norm > 0 & e_an_norm > 0 & e_swot_norm > 0]

# Residualize on log scale (as the reviewer suggests)
resid_log <- function(y, x, z) {
  ry <- rank(y); rx <- rank(x); rz <- rank(z)
  m <- lm(ry ~ rz); res_y <- resid(m)
  m <- lm(rx ~ rz); res_x <- resid(m)
  cor(res_y, res_x, method = "spearman")
}

# Open-loop error (SWOT held fixed)
rho_ol <- resid_log(a$e_an_norm, a$e_ol_norm, a$e_swot_norm)

# SWOT error (Open-loop held fixed)
rho_swot <- resid_log(a$e_an_norm, a$e_swot_norm, a$e_ol_norm)

cat("Partial Spearman (Open-loop error, SWOT held fixed):", round(rho_ol, 2), "\n")
cat("Partial Spearman (SWOT error, Open-loop held fixed):", round(rho_swot, 2), "\n")