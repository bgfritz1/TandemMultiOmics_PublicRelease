#======================================================================
# FIGURE 1: TLSS Severity 
#======================================================================

#1A - Study Overview ======================================================================

project_overview <- ggdraw() + 
  draw_image(
    magick::image_read_pdf(
      file.path(here::here(), "extra", "Tandem_Article_StudyDesign.pdf"), density = 600
    )
  )

#1B - TLSS Heatmap  ======================================================================

# Uncomment Below if using GDPR sensitive data

## Input and prepare data-----GDPR Sensitive!!!!!!--------------------
#
#df_tlss_total <- read_delim(file.path(tab_dir, "01_df_tlss_total.csv")) %>% column_to_rownames("study_id")
#df_tlss_region <- read_delim(file.path(tab_dir, "01_df_tlss_region.csv")) %>% column_to_rownames("study_id")
#df_tlss_categories <- read_delim(file.path(tab_dir, "tlss", "df_tlss_response.csv"))
#
## Ensure that rownames are the same for total and region 
#if (!all(row.names(df_tlss_total) == row.names(df_tlss_region))) {
# stop("ERROR: Not all rownames from tlss total and tlss region match. This will mess up the heatmaps")
#} 
#
#if (!all(row.names(df_tlss_total) == df_tlss_categories$study_id)) {
# stop("ERROR: Not all rownames from tlss total and tlss categories match. This is unexpected.")
#} 
#
## Remove identifiers 
#row.names(df_tlss_total) <- NULL
#row.names(df_tlss_region) <- NULL
#row.names(df_tlss_categories) <- NULL
#
## Write de-identified data 
#write_csv(df_tlss_total, file.path(tab_dir, "01_df_tlss_total_DeIdentified.csv"))
#write_csv(df_tlss_region, file.path(tab_dir, "01_df_tlss_region_DeIdentified.csv"))
#write_csv(df_tlss_categories, file.path(tab_dir, "01_df_tlss_categories_DeIdentified.csv"))

# Prepare Heatmaps --------------------------------------------------------------------------

df_tlss_total <- read_delim(file.path(tab_dir, "01_df_tlss_total_DeIdentified.csv"))
df_tlss_region <- read_delim(file.path(tab_dir, "01_df_tlss_region_DeIdentified.csv"))
df_tlss_categories <- read_delim(file.path(tab_dir, "01_df_tlss_categories_DeIdentified.csv"))

# Calculate clustering across all TLSS categories
row_clusters <- dist(df_tlss_region)
row_hclust <- hclust(row_clusters, method = "ward.D2")

# Total TLSS Heatmap-----------------------------------

# Fix column names 
colnames(df_tlss_total) <- gsub("tlss_total","Visit",colnames(df_tlss_total))

# Make Heatmap
total_hmap <- generate_heatmap(df_tlss_total, 
  "Total", 
  "TLSS Total", 
  cluster_rows = as.dendrogram(row_hclust))

# Individual TLSS Category Heatmaps------------ 

# Extract data for each TLSS region to list

regions <- unique(stringr::str_extract(colnames(df_tlss_region), "_\\w+_"))
regions <- gsub("_", "", regions)

hm_regions <- lapply(regions, function(region) {
  #Extract region data
  df <- df_tlss_region[, grepl(region, colnames(df_tlss_region))]

  #Fix colnames
  colnames(df) <- gsub(
    paste0("tlss", "_", region),
    "Visit", 
    colnames(df))
  
  # Generate region heatmaps
  generate_heatmap(df, stringr::str_to_title(region), region, 
      cluster_rows = as.dendrogram(row_hclust), 
      split_rows = 3, show_heatmap_legend = FALSE)
})

# Combine Regions into single heatmap
region_hmap <- Reduce("+", hm_regions)

# Make Combined, total + region heatmap S
combined_hmap <- region_hmap + total_hmap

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

combined_hmap_wAnnot <- combined_hmap + annot_prog

#1C - TLSS Heatmap  ======================================================================

pos_jit <- position_jitter(width = 0.15, height = 0, seed = 42)

plt_tlss_visit <- df_tlss_total %>%
  mutate(pseudo_id = row_number()) %>%
  pivot_longer(cols = !pseudo_id, names_to = c("var", "day"),
               names_sep = "_", values_to = "tlss") %>%
  mutate(day = factor(day, levels = 1:10)) %>%
  ggplot(aes(x = day, y = tlss)) +
    geom_line(aes(group = pseudo_id), position = pos_jit, alpha = 0.1) +
    geom_point(position = pos_jit, size = 1, alpha = 0.7) +
    geom_boxplot(width = 0.5, alpha = 0.5, color = "#3d3d3d",
                 outlier.shape = NA) +
    geom_vline(xintercept = 5.5, linetype = "dashed") +
    labs(title = "TLSS Distribution by Day", x = "Day", y = "Total TLSS")


#1D - TLSS Progression Categories ========================================================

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
         caption =  "Early-onset: Initial TLSS >4, Max TLSS >7\n Optimal: Initial TLSS <4, Max TLSS >7\n Low: Minimal TLSS change") +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
      axis.text.x = element_text(size = 9, face = "bold", angle = 25, hjust = 1),
      panel.grid.major.x = element_blank(), 
      legend.position = "none",
      theme(plot.margin = unit(c(1,1,1,1), "cm"))
    )

# Make the final plot ========================================================================

lay <- rbind(
  c(1,1,1,1),
  c(2,2,2,3),
  c(2,2,2,4)
)

#Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

#Convert heatmaps to grobs 
g <- list(
  project_overview,
  grid.grabExpr(
    draw(combined_hmap_wAnnot)
  ),
  plt_tlss_visit,
  plt_flare_categories
)

p.final <- arrangeGrob(grobs=g, layout_matrix = lay)

p <- as_ggplot(p.final) +
  cowplot::draw_plot_label(
    label = c("A", "B", "C", "D"), 
    x = c(0, 0, 0.72, 0.72), 
    y = c(1, 0.70, 0.70, 0.35)
  )

ggsave(filename = file.path(fig_dir, "Fig1_Manu_NoIDs.png"),
       p, width = 10, height = 10, bg = "white")










