#source('./source/libs.R')
source('./src/palettes.R')
#library(extrafont)
library(grid) 
#font_import()  #run first time
#loadfonts(device = "win")

font <- "Helvetica" #Set font type for all fonts

theme_generic <- theme_bw() +
  theme(plot.title = element_text(family = font, size = 28, face = "bold", color = "#222222"), 
        plot.subtitle = element_text(family = font, size = 22, margin = margin(9, 0, 9, 0)), 
        plot.caption = element_blank(),
        axis.ticks.length = unit(-0.2, "cm"),  
        axis.title.x = element_text(margin = unit(c(0.3, 0, 0, 0), "cm"),
                                    family = font, size = 14, color = "#222222"), 
        axis.text.x = element_text(margin = unit(c(0.5, 0, 0, 0), "cm"), 
                                   family = font, size = 12, color = "#222222"),
        axis.title.y = element_text(margin = unit(c(0, 0.3, 0, 0), "cm"), 
                                    family = font, size = 14, color = "#222222"), 
        axis.text.y = element_text(margin = unit(c(0, 0.5, 0, 0), "cm"), 
                                   family = font, size = 12, color = "#222222"),
        legend.title = element_text(family = font, size = 12, color = "#222222"),  
        legend.text = element_text(family = font, size = 12, color = "#222222"),
        legend.key = element_blank(),
        legend.position = c("bottom"), # position the legend in the upper left 
        legend.direction = "horizontal")

theme_small <- theme_bw() +
  theme(plot.title = element_text(family = font, size = 14, face = "bold", color = "#222222"), 
        plot.subtitle = element_text(family = font, size = 10, margin = margin(9, 0, 9, 0)), 
        plot.caption = element_blank(),
        axis.ticks.length = unit(-0.2, "cm"),  
        axis.title.x = element_text(margin = unit(c(0.3, 0, 0, 0), "cm"),
                                    family = font, size = 8, color = "#222222"), 
        axis.text.x = element_text(margin = unit(c(0.5, 0, 0, 0), "cm"), 
                                   family = font, size = 8, color = "#222222"),
        axis.title.y = element_text(margin = unit(c(0, 0.3, 0, 0), "cm"), 
                                    family = font, size = 8, color = "#222222"), 
        axis.text.y = element_text(margin = unit(c(0, 0.5, 0, 0), "cm"), 
                                   family = font, size = 8, color = "#222222"),
        legend.title = element_text(family = font, size = 8, color = "#222222"),  
        legend.text = element_text(family = font, size = 8, color = "#222222"),
        legend.key = element_blank())


theme_very_small <- theme_bw() +
  theme(plot.title = element_text(family = font, size = 10, face = "bold", color = "#222222"), 
        plot.subtitle = element_text(family = font, size = 8, margin = margin(9, 0, 9, 0)), 
        plot.caption = element_blank(),
        axis.ticks.length = unit(-0.1, "cm"),  
        axis.title.x = element_text(margin = unit(c(0.3, 0, 0, 0), "cm"),
                                    family = font, size = 8, color = "#222222"), 
        axis.text.x = element_text(margin = unit(c(0.5, 0, 0, 0), "cm"), 
                                   family = font, size = 8, color = "#222222"),
        axis.title.y = element_text(margin = unit(c(0, 0.3, 0, 0), "cm"), 
                                    family = font, size = 8, color = "#222222"), 
        axis.text.y = element_text(margin = unit(c(0, 0.5, 0, 0), "cm"), 
                                   family = font, size = 8, color = "#222222"),
        legend.title = element_text(family = font, size = 8, color = "#222222"),  
        legend.text = element_text(family = font, size = 8, color = "#222222"),
        legend.key = element_blank())

theme_harvard <- theme_minimal() + # start with a minimal theme and add what we need
  theme(text = element_text(color = "gray20"),
        legend.position = c("top"), # position the legend in the upper left 
        legend.direction = "horizontal",
        legend.justification = 0.1, # anchor point for legend.position.
        legend.text = element_text(size = 11, color = "gray10"),
        axis.text = element_text(face = "italic"),
        axis.title.x = element_text(vjust = -1), # move title away from axis
        axis.title.y = element_text(vjust = 2), # move away for axis
        axis.ticks.y = element_blank(), # element_blank() is how we remove elements
        axis.line = element_line(color = "gray40", size = 0.5),
        axis.line.y = element_blank(),
        panel.grid.major = element_line(color = "gray50", size = 0.5),
        panel.grid.major.x = element_blank())

theme_bbc <- 
  theme(plot.title = element_text(family = font, size = 28, face = "bold", color = "#222222"), 
        plot.subtitle = element_text(family = font, size = 22, margin = margin(9, 0, 9, 0)), 
        plot.caption = element_blank(),
        legend.position = "top", 
        legend.text.align = 0, 
        legend.background = element_blank(),
        legend.title = element_blank(), 
        legend.key = element_blank(),
        legend.text = element_text(family = font, size = 18, color = "#222222"), 
        axis.title = element_blank(),
        axis.text = element_text(family = font, size = 18, color = "#222222"), 
        axis.text.x = element_text(margin = margin(5, b = 10)), 
        axis.ticks = element_blank(), 
        axis.line = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(color = "#cbcbcb"),
        panel.grid.major.x = element_blank(), 
        panel.background = element_blank(),
        strip.background = element_rect(fill = "white"),
        strip.text = element_text(size = 22, hjust = 0))

theme_python <- theme_minimal(base_size = 11) + 
  theme(
    # Canvas & Background
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    
    # Typography
    plot.title = element_text(family = font, size = 12, face = "bold", color = "#222222", hjust = 0),
    plot.subtitle = element_text(family = font, size = 10, color = "#555555", margin = margin(b = 6)),
    plot.caption = element_blank(),
    
    # Axes lines and ticks (Python/Matplotlib framed or bottom-left style)
    axis.line = element_line(color = "#333333", linewidth = 0.5),
    axis.ticks = element_line(color = "#333333", linewidth = 0.5),
    axis.ticks.length = unit(3, "pt"), 
    
    # Tight spacing between axis labels, text, and ticks
    axis.title.x = element_text(family = font, size = 9, color = "#222222", margin = margin(t = 4, b = 2)),
    axis.text.x = element_text(family = font, size = 8, color = "#333333", margin = margin(t = 2)),
    axis.title.y = element_text(family = font, size = 9, color = "#222222", margin = margin(r = 4, l = 2)),
    axis.text.y = element_text(family = font, size = 8, color = "#333333", margin = margin(r = 2)),
    
    # Grid lines (Subtle, thin Python style)
    panel.grid.major = element_line(color = "#E5E5E5", linewidth = 0.4, linetype = "solid"),
    panel.grid.minor = element_line(color = "#F2F2F2", linewidth = 0.2, linetype = "solid"),
    
    # Facet Strips (Clean grey/white headers)
    strip.background = element_rect(fill = "#F2F2F2", color = "#CCCCCC", linewidth = 0.4),
    strip.text = element_text(family = font, size = 9, face = "bold", color = "#222222", margin = margin(4, 4, 4, 4)),
    
    # Legend settings
    legend.title = element_text(family = font, size = 9, face = "bold", color = "#222222"),
    legend.text = element_text(family = font, size = 8, color = "#222222"),
    legend.key = element_blank(),
    legend.background = element_rect(fill = "white", color = "#DDDDDD", linewidth = 0.3),
    
    # Overall plot margins (tighter padding)
    plot.margin = margin(t = 6, r = 6, b = 6, l = 6)
  )

theme_matplotlib <- theme_bw(base_size = 10) + 
  theme(
    # Ensure white panel background and clear border frame
    panel.background = element_rect(fill = "white", color = NA),
    panel.border = element_rect(color = "black", linewidth = 0.6, fill = NA),
    plot.background = element_rect(fill = "white", color = NA),
    
    # Grid lines (light, subtle grey grid matching matplotlib's grid=True)
    panel.grid.major = element_line(color = "#E5E5E5", linewidth = 0.4, linetype = "solid"),
    panel.grid.minor = element_blank(), # Matplotlib usually hides minor grids by default
    
    # Crisper axis ticks pointing inwards or standard black lines
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    axis.text = element_text(color = "black", size = 9),
    axis.title = element_text(color = "black", size = 10),
    
    # Legend settings (borderless and clean)
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    legend.key = element_blank(),
    legend.title = element_blank(), 
    legend.text = element_text(size = 8),
    legend.position = c(0.15, 0.85), # Places legend neatly inside top-left of the panel
    
    # Facet strip settings if using facets
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.6),
    strip.text = element_text(face = "bold", size = 10, color = "black"),
    
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5)
  )
