#Generates Fig.S3 for supplemetary figure

library(data.table)
library(ggplot2)
library(patchwork)
library(hydroGOF)
source("src/main.R")

# ==============================================================================
# 1. COMPUTE STATION KGE METRICS
# ==============================================================================
q_assim   <- fread("./output/assimilated_q.csv")
open_loop <- fread("./output/openloop_q.csv")
usgs      <- fread("./data/preprocessed/usgs.csv")

if ("V1" %in% names(q_assim))   setnames(q_assim, "V1", "date")
if ("V1" %in% names(open_loop)) setnames(open_loop, "V1", "date")

q_long    <- melt(q_assim, id.vars = "date", variable.name = "station", value.name = "q_assim")
ol_long   <- melt(open_loop, id.vars = "date", variable.name = "station", value.name = "open_loop")
usgs_long <- melt(usgs, id.vars = "date", variable.name = "station", value.name = "usgs")

merged_dt <- usgs_long[ol_long, on = .(date, station)][q_long, on = .(date, station)]
merged_dt[, `:=`(
  usgs      = as.numeric(usgs),
  open_loop = as.numeric(open_loop),
  q_assim   = as.numeric(q_assim)
)]
merged_dt[usgs < 0, usgs := NA_real_]
merged_dt <- merged_dt[!is.na(usgs) & !is.na(open_loop) & !is.na(q_assim)]

metrics <- merged_dt[, .(
  base    = notebook_kge(open_loop, usgs),
  da_kge  = notebook_kge(q_assim, usgs)
), by = station][!is.na(base) & !is.na(da_kge)]

metrics[, `:=`(
  delta = da_kge - base,
  class = factor(
    fifelse(da_kge - base > 0, "Improved", "Degraded"),
    levels = c("Degraded", "Improved")
  )
)]

# ==============================================================================
# 2. BASELINE OPEN-LOOP KGE TERCILES & LABELS ("[-4.6,0.16]\n(n = 18)", etc.)
# ==============================================================================
OUT_FILE    <- "./fig/supp_skill_change_by_baseline.png"
METRIC      <- "KGE"
axis_lab    <- "KGE"
NEUTRAL_THR <- 0
YLIM        <- NULL

tercile_breaks <- quantile(metrics$base, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE)
metrics[, raw_grp := cut(
  base,
  breaks = tercile_breaks,
  include.lowest = TRUE,
  dig.lab = 2
)]

grp_counts <- metrics[, .(n = .N), by = raw_grp][order(raw_grp)]
grp_counts[, group_lab := sprintf("%s\n(n = %d)", as.character(raw_grp), n)]

metrics <- grp_counts[, .(raw_grp, group_lab)][metrics, on = "raw_grp"]
metrics[, group_lab := factor(group_lab, levels = grp_counts$group_lab)]

cols <- c(
  "Degraded" = "#ff7f00",
  "Improved" = "#2b6cb0"
)

base_theme <- theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey95")
  )

if (is.null(YLIM)) {
  YLIM <- range(
    quantile(metrics$delta, c(0.03, 0.97), na.rm = TRUE),
    -2 * NEUTRAL_THR,
    2 * NEUTRAL_THR
  )
}

# ==============================================================================
# 3. PANELS & COMBINED FIGURE
# ==============================================================================
col_scale  <- scale_colour_manual(name = NULL, values = cols, drop = FALSE)
fill_scale <- scale_fill_manual(name = NULL, values = cols, drop = FALSE)
thr_lines  <- geom_hline(
  yintercept = c(-NEUTRAL_THR, NEUTRAL_THR),
  linetype = "dashed",
  colour = "grey40"
)

# (a) Distribution within baseline KGE terciles
pa <- ggplot(metrics, aes(group_lab, delta)) +
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.6) +
  thr_lines +
  geom_boxplot(outlier.shape = NA, fill = "grey82", colour = "grey30", width = 0.55) +
  geom_jitter(aes(colour = class), width = 0.12, size = 1.8, alpha = 0.9) +
  col_scale +
  coord_cartesian(ylim = YLIM) +
  labs(
    x = paste("Baseline open-loop", axis_lab, "group"),
    y = paste0("\u0394", axis_lab, " (DA \u2212 OL)")
  ) +
  base_theme

# (b) Share of improved / degraded stations
bars <- metrics[, .N, by = .(group_lab, class)][, pct := 100 * N / sum(N), by = group_lab]
pb <- ggplot(bars, aes(group_lab, pct, fill = class)) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = ifelse(pct >= 5, sprintf("%.0f%%", pct), "")),
    position = position_stack(vjust = 0.5),
    colour = "white",
    size = 3.5,
    fontface = "bold"
  ) +
  fill_scale +
  labs(
    x = paste("Baseline open-loop", axis_lab, "group"),
    y = "Fraction of stations (%)"
  ) +
  base_theme

fig <- (pa | pb) +
  plot_annotation(tag_levels = "a") &
  theme(
    legend.position = "bottom",
    text = element_text(size = 12),
    legend.text = element_text(size = 12),
    legend.key.size = unit(0.6, "cm"),
    legend.spacing.x = unit(0.2, "cm")
  )

print(fig)
dir.create(dirname(OUT_FILE), showWarnings = FALSE, recursive = TRUE)
ggsave(OUT_FILE, fig, width = 10, height = 5.5, dpi = 300)