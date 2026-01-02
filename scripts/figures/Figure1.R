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
df_tlss_categories <- read_delim(file.path(tab_dir, "tlss", "df_tlss_response.csv"))

out_dir = file.path(fig_dir, "tlss")

# Create output directory if it doesn't exist
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

#Import Study Design Figure
project_image <- ggdraw() + 
draw_image(
  magick::image_read_pdf(
    file.path(here::here(), "extra", "Tandem_Article_StudyDesign.pdf"), density = 600
  )
)

# Fix TLSS labels 
colnames(df_tlss_region) <- gsub("lichenif", "lichenification", colnames(df_tlss_region))

# Make the heatmaps 
heatmaps <- list(
  tlss = generate_EASI_TLSS_heatmaps("tlss", df_total = df_tlss_total, df_region = df_tlss_region, n_split = 3),
  easi = generate_EASI_TLSS_heatmaps("easi", df_total = df_easi_total, df_region = df_easi_region), 
  itch = generate_heatmap(df_itch, "Itch", "Itch Score", cluster_rows = TRUE),
  poem = generate_heatmap(df_poem, "POEM", "POEM Score", cluster_rows = TRUE)
)

# Add TLSS progression to TLSS heatmap 
order_flare_progression <- df_tlss_categories$flare_progression #order labels
annot_prog <- ComplexHeatmap::rowAnnotation(
  `Flare\nResponse` = order_flare_progression, 
  annotation_name_gp = grid::gpar(fontsize = 9), 
  col = list(`Flare\nResponse` = c(
    "Early-onset" = "#E74C3C",
    "Optimal" = "#F39C12",
    "Low" = "#3498DB"
  ))
)

heatmaps[["tlss"]]$combined <- heatmaps[["tlss"]]$combined + annot_prog 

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


# TLSS Progression Categories: 

plt_flare_categories <- df_tlss_categories %>%
  group_by(flare_progression) %>%
  summarize(
    n_participants = n(),
    .groups = "drop"
  ) %>%
  ggplot(aes(x = flare_progression, y = n_participants, fill = flare_progression)) +
    geom_bar(stat = "identity", width = 0.7, color = "black") +
    geom_text(aes(label = n_participants), vjust = 1.3, size = 4, fontface = "bold") +
    scale_fill_manual(values = c("Early-Onset" = "#E74C3C",
                                "Optimal" = "#F39C12", 
                                "Low" = "#3498DB")) +
    labs(title = "Flare Progression Categories",
         x = NULL,
         y = "Number of Participants",
         caption =  "Early-onset: Initial TLSS >4, Max TLSS >7\n• Optimal: Initial TLSS <4, Max TLSS >7\n• Low: Minimal TLSS change") +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
      axis.text.x = element_text(size = 9, face = "bold", angle = 25, hjust = 1),
      panel.grid.major.x = element_blank(), 
      legend.position = "none",
      theme(plot.margin = unit(c(1,1,1,1), "cm"))
    )


# Combine into final Figure 1
# Plot Layout
lay <- rbind(
  c(1,1,1,1),
  c(2,2,2,3),
  c(2,2,2,4)
)

#Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

#Convert heatmaps to grobs 
g <- list(
  project_image,
  grid.grabExpr(
    draw(heatmaps[["tlss"]]$combined)
  ),
  tlss_long,
  plt_flare_categories
)

p.final <- arrangeGrob(grobs=g, layout_matrix = lay)

p <- as_ggplot(p.final) +
  cowplot::draw_plot_label(
    label = c("A", "B", "C", "D"), 
    x = c(0, 0, 0.72, 0.72), 
    y = c(1, 0.70, 0.70, 0.35)
  )

ggsave(filename = file.path(out_dir, "Fig1_Final.png"),
       p, width = 10, height = 10, bg = "white")

# Save individual components for reuse if needed
save_plot_as_pdf(heatmaps[["easi"]]$combined, "plt_hmap_easi_combined.pdf")
save_plot_as_pdf(heatmaps[["tlss"]]$combined, "plt_hmap_tlss_combined.pdf")
save_plot_as_pdf(tlss_long, "plt_tlss_time.pdf")
save_plot_as_pdf(heatmaps[["itch"]], "plt_hmap_itch.pdf")
save_plot_as_pdf(heatmaps[["poem"]], "plt_hmap_poem.pdf")

# Save individual components for reuse if needed
save_plot_as_png(heatmaps[["easi"]]$combined, "plt_hmap_easi_combined.png")
save_plot_as_png(heatmaps[["tlss"]]$combined, "plt_hmap_tlss_combined.png")
save_plot_as_png(tlss_long, "plt_tlss_time.png")
save_plot_as_png(heatmaps[["itch"]], "plt_hmap_itch.png")
save_plot_as_png(heatmaps[["poem"]], "plt_hmap_poem.png")