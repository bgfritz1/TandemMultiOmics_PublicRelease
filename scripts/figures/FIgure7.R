#------------------------------------------------------------------------------
# Figure 7: Combined Lipid Analysis Figure for Publication
#------------------------------------------------------------------------------
# This script creates a multi-panel, publication-quality figure summarizing lipid analyses
# Panels: (A) Total lipid over time, (B) Lipid groups over time, (C) Total lipid by group, (D) LE-NL difference for TAG

# Load required libraries
library(ggplot2)
library(patchwork)
library(forcats)
library(dplyr)
library(readr)

# Load data and plots from analysis
source(paste0(here::here(), "/scripts/analysis/Lipid_Analysis.R"))

# Select a representative lipid group for panel D (e.g., first plot in list)
plt_diff_example <- list_plt_lipid_groups[[1]]

# Combine panels into a single figure (2x2 layout) and add panel tags
figure7 <- (plot_total_lipid_longit + test) / (plt_lipid_groups + plt_diff_example)
figure7 <- figure7 + patchwork::plot_annotation(tag_levels = 'A')

# Export figure in high resolution
fig_dir <- file.path(here::here(), "results", "generated_figures")
ggsave(file.path(fig_dir, "Figure7_combined.png"), figure7, width = 16, height = 12, units = "in", dpi = 300, bg = "white")
#ggsave(file.path(fig_dir, "Figure7_combined.pdf"), figure7, width = 16, height = 12, units = "in", dpi = 300, bg = "white")

#------------------------------------------------------------------------------
# End Figure 7
#------------------------------------------------------------------------------
