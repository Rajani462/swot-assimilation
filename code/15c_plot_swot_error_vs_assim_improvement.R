
# Generate Fig. 8 for the manuscript

# ==============================================================================
# 0. SETUP & LIBRARIES
# ==============================================================================
library(data.table)
library(ggplot2)
library(scales)
library(patchwork)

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
# 2. HARD-CODE THE BIN CONFIDENCE INTERVALS
# ==============================================================================
# These are taken directly from my Python_notebook output to ensure perfect alignment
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

p_combined

# ==============================================================================
# 6. SAVE
# ==============================================================================
ggsave("./fig/15c_fig10_final.png", p_combined,
       width = 6.5, height = 7.5, units = "in", dpi = 300)

cat("\nFinal combined figure saved to ./fig/15c_fig10_final.png\n")

