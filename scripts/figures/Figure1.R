#-----------------------------------------------------------------------------
# FIGURE 1: CLINICAL SCORES
#-----------------------------------------------------------------------------
message("Generating Figure 1: Clinical Scores")

# Source the configuration file (for paths, parameters, color schemes)
source(file.path(here::here(), "scripts/00_config.R"))
source(file.path(here::here(), "scripts/figures/FigureFunctions.R"))

# Import required data
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))
df_easi_total <- read_delim(file.path(tab_dir, "01_df_easi_total.csv")) %>% column_to_rownames("study_id")
df_easi_region <- read_delim(file.path(tab_dir, "01_df_easi_region.csv")) %>% column_to_rownames("study_id")
df_tlss_total <- read_delim(file.path(tab_dir, "01_df_tlss_total.csv")) %>% column_to_rownames("study_id")
df_tlss_region <- read_delim(file.path(tab_dir, "01_df_tlss_region.csv")) %>% column_to_rownames("study_id")
df_poem <- read_delim(file.path(tab_dir, "01_df_poem.csv")) %>% column_to_rownames("study_id")
df_itch <- read_delim(file.path(tab_dir, "01_df_itch.csv")) %>% column_to_rownames("study_id")

# Make the heatmaps 
heatmaps <- list(
  tlss = generate_EASI_TLSS_heatmaps("tlss", df_total = df_tlss_total, df_region = df_tlss_region),
  easi = generate_EASI_TLSS_heatmaps("easi", df_total = df_easi_total, df_region = df_easi_region), 
  itch = generate_heatmap(df_itch, "Itch", "Itch Score", cluster_rows = TRUE),
  poem = generate_heatmap(df_poem, "POEM", "POEM Score", cluster_rows = TRUE)
)

# TLSS over time plot
tlss_long <- df_tlss_total %>% 
  rownames_to_column("study_id") %>%
  pivot_longer(cols = !study_id, names_to = c("var", "day"), names_sep = "_total_", values_to = "tlss") %>% 
  mutate(day = factor(day, levels = c(1:10))) %>% 
  ggplot(aes(x = day, y = tlss)) +
  geom_jitter(width = 0.1, size = 1, alpha = 0.7) +
  geom_boxplot(width = 0.5, alpha = 0.5, color = "#3d3d3d", outlier.shape = NA) + 
  geom_vline(xintercept = 5.5, linetype = "dashed") +
  labs(title = "TLSS Distribution by Day", x = "Day", y = "Total TLSS")

# Combine into final Figure 1
# Plot Layout
lay <- rbind(
  c(1,1,3),
  c(1,1,3),
  c(1,1,4),
  c(2,2,4),
  c(2,2,5),
  c(2,2,5)
)

#Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

#Convert heatmaps to grobs 
g <- list(
  grid.grabExpr(draw(heatmaps[["easi"]]$combined)),
  grid.grabExpr(draw(heatmaps[["tlss"]]$combined)),
  tlss_long,
  grid.grabExpr(draw(heatmaps[["itch"]])),
  grid.grabExpr(draw(heatmaps[["poem"]]))
)

p.final <- arrangeGrob(grobs=g, layout_matrix = lay)

p <- as_ggplot(p.final) +
  cowplot::draw_plot_label(label = c(
    "A", 
    "B",
    "C",
    "D",
    "E"
  ))

ggsave(filename = file.path(fig_dir, "Fig1_Final.png"),
       p, width = 10, height = 10, bg = "white")

# Save individual components for reuse if needed
save_plot_as_pdf(heatmaps[["easi"]]$combined, "plt_hmap_easi_combined.pdf")
save_plot_as_pdf(heatmaps[["tlss"]]$combined, "plt_hmap_tlss_combined.pdf")
save_plot_as_pdf(tlss_long, "plt_tlss_time.pdf")
save_plot_as_pdf(heatmaps[["itch"]], "plt_hmap_itch.pdf")
save_plot_as_pdf(heatmaps[["poem"]], "plt_hmap_poem.pdf")