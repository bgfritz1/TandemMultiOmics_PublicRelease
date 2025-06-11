#------------------------------------------------------------------------------
# FIGURE 2: MICROBIOME CLUSTERING AND FLARE PROGRESSION CORRELATION
#------------------------------------------------------------------------------
message("Generating Figure 2: Microbiome Clustering and Flare Progression")

# Setup -----------------------------------------------------------------------
rm(list = ls()) # Clear the environment

# Configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))
source(paste0(here::here(), "/scripts/figures/FigureFunctions.R"))

# Import required data
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))
microbiome_results <- read_rds(file.path(tab_dir, "micro", "analysis.rds"))

# Load additional microbiome data files
df_alpha <- read_delim(file.path(tab_dir, "micro", "df_alpha_diversity_inclmeta.csv"))
df_beta <- read_delim(file.path(tab_dir, "micro", "df_beta_diversity.csv"))
beta_kmeans <- read_delim(file.path(tab_dir, "micro", "beta_kmeans.csv"))
cluster_associations <- read_delim(file.path(tab_dir, "micro", "cluster_associations.csv"))
cluster_stability <- read_delim(file.path(tab_dir, "micro", "cluster_stability.csv"))
top_taxa_cluster <- read_delim(file.path(tab_dir, "micro", "top_taxa_cluster.csv"))
alpha_models_cluster <- read_delim(file.path(tab_dir, "micro", "alpha_model_summary_byCluster.csv"))
tlss_predictions <- read_delim(file.path(tab_dir, "micro", "tlss_predictions.csv"))
tlss_longitudinal <- read_delim(file.path(tab_dir, "micro", "tlss_longitudinal_data.csv"))
tlss_response <- read_delim(file.path(tab_dir, "tlss", "df_tlss_response.csv"))

#' Create Figure 2: Microbiome Clustering and Flare Progression
#'
#' This figure supports the results section "AD participants stratify by distinct 
#' microbial profiles, which correlate to flare progression"
#'
createMicrobiomeClusteringFigure <- function(out_dir = file.path(fig_dir, "microbiome"),
                                           width = 16,
                                           height = 12,
                                           dpi = 300) {
  
  # Create output directory if it doesn't exist
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  # Initialize list to store individual figures
  figures <- list()
  
  # --------------------------------------------------------------------------
  # A. Alpha Diversity by Skin Type - Overall Pattern
  # --------------------------------------------------------------------------
  
  message("Creating alpha diversity overview...")
  
  # Prepare alpha diversity data
  alpha_plot_data <- df_alpha %>%
    filter(skin_type %in% c("LE", "NL")) %>%
    mutate(
      visit_num = as.numeric(visit),
      study_period = factor(study_period, levels = c("flare", "treatment")),
      skin_type = factor(skin_type, levels = c("LE", "NL"))
    ) %>%
    left_join(beta_kmeans, by = "sample") %>%
    mutate(cluster = factor(cluster))
  
  # Main alpha diversity boxplot by skin type and period
  fig_alpha_overview <- alpha_plot_data %>%
    ggplot(aes(x = study_period, y = Shannon, fill = skin_type)) +
    geom_boxplot(alpha = 0.8, outlier.alpha = 0.6) +
    geom_point(position = position_jitterdodge(dodge.width = 0.75, jitter.width = 0.2),
               alpha = 0.4, size = 0.8) +
    scale_fill_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
    scale_x_discrete(labels = c("flare" = "Flare Period", "treatment" = "Treatment Period")) +
    labs(
      title = "Alpha Diversity by Study Period",
      subtitle = "Shannon diversity shows minimal overall differences between skin types",
      x = "Study Period",
      y = "Shannon Diversity Index",
      fill = "Skin Type"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),
      legend.position = "bottom",
      panel.grid.minor = element_blank()
    )
  
  figures$alpha_overview <- fig_alpha_overview
  
  # --------------------------------------------------------------------------
  # B. Beta Diversity PCoA with K-means Clusters
  # --------------------------------------------------------------------------
  
  message("Creating beta diversity clustering plots...")
  
  # Perform PCoA on beta diversity distances
  beta_matrix <- as.matrix(df_beta[, -1])
  rownames(beta_matrix) <- df_beta$sample
  beta_pcoa <- ape::pcoa(as.dist(beta_matrix))
  
  # Prepare PCoA data with metadata
  pcoa_data <- data.frame(
    sample = df_beta$sample,
    PC1 = beta_pcoa$vectors[, 1],
    PC2 = beta_pcoa$vectors[, 2]
  ) %>%
    left_join(meta, by = "sample") %>%
    left_join(beta_kmeans, by = "sample") %>%
    left_join(tlss_response, by = "study_id") %>%
    filter(skin_type %in% c("LE", "NL")) %>%
    mutate(
      cluster = factor(cluster),
      skin_type = factor(skin_type, levels = c("LE", "NL"))
    )
  
  # Calculate variance explained
  var_explained <- beta_pcoa$values$Relative_eig
  pc1_var <- round(var_explained[1] * 100, 1)
  pc2_var <- round(var_explained[2] * 100, 1)
  
  # Beta diversity clustering plot
  fig_beta_clusters <- pcoa_data %>%
    ggplot(aes(x = PC1, y = PC2, color = cluster, shape = skin_type)) +
    geom_point(size = 2.5, alpha = 0.8) +
    stat_ellipse(aes(group = cluster), level = 0.68, linetype = "dashed", alpha = 0.7) +
    scale_color_manual(values = TLSS_clust_cols, name = "Microbiome\nCluster") +
    scale_shape_manual(values = c("LE" = 16, "NL" = 17), labels = SkinTypeLabels) +
    labs(
      title = "Microbiome Beta Diversity Clustering",
      subtitle = "Three distinct microbiome clusters identified by k-means",
      x = paste0("PC1 (", pc1_var, "%)"),
      y = paste0("PC2 (", pc2_var, "%)"),
      shape = "Skin Type"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),
      legend.position = "bottom",
      legend.box = "horizontal"
    ) +
    guides(
      color = guide_legend(override.aes = list(size = 3)),
      shape = guide_legend(override.aes = list(size = 3))
    )
  
  figures$beta_clusters <- fig_beta_clusters
  
  # --------------------------------------------------------------------------
  # C. Cluster Correlations with Clinical Variables
  # --------------------------------------------------------------------------
  
  message("Creating cluster correlation plot...")
  
  # Read cluster associations and create correlation plot
  cluster_corr_data <- read_delim(file.path(tab_dir, "micro", "cluster_associations.csv")) %>%
    mutate(
      variable_clean = case_when(
        variable == "study_id" ~ "Study ID",
        variable == "flare_progression" ~ "Flare Progression",
        variable == "skin_type" ~ "Skin Type",
        variable == "study_period" ~ "Study Period",
        variable == "visit" ~ "Visit",
        variable == "total_tlss" ~ "Total TLSS",
        TRUE ~ variable
      ),
      significance = case_when(
        p_value < 0.001 ~ "***",
        p_value < 0.01 ~ "**", 
        p_value < 0.05 ~ "*",
        TRUE ~ ""
      ),
      log_p = -log10(p_value)
    )
  
  fig_cluster_correlations <- cluster_corr_data %>%
    ggplot(aes(x = reorder(variable_clean, log_p), y = log_p)) +
    geom_col(aes(fill = test_type), alpha = 0.8) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", alpha = 0.7) +
    geom_text(aes(label = significance), vjust = -0.5, size = 4, fontface = "bold") +
    scale_fill_manual(values = c("chi-square" = "#2E86AB", "ANOVA" = "#A23B72")) +
    labs(
      title = "Cluster Associations with Clinical Variables",
      subtitle = "Microbiome clusters correlate strongly with study ID and flare progression",
      x = "Clinical Variable",
      y = "-log₁₀(p-value)",
      fill = "Test Type"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "bottom",
      panel.grid.minor = element_blank()
    ) +
    annotate("text", x = 1, y = max(cluster_corr_data$log_p) * 0.9, 
             label = "p < 0.05", color = "red", size = 3)
  
  figures$cluster_correlations <- fig_cluster_correlations
  
  # --------------------------------------------------------------------------
  # D. Cluster Stability Throughout Study
  # --------------------------------------------------------------------------
  
  message("Creating cluster stability plot...")
  
  # Create stability plot
  stability_summary <- cluster_stability %>%
    group_by(skin_type) %>%
    summarise(
      median_stability = median(stability) * 100,
      q25 = quantile(stability, 0.25) * 100,
      q75 = quantile(stability, 0.75) * 100,
      n_patients = n(),
      .groups = 'drop'
    )
  
  fig_cluster_stability <- cluster_stability %>%
    mutate(stability_pct = stability * 100) %>%
    ggplot(aes(x = skin_type, y = stability_pct, fill = skin_type)) +
    geom_boxplot(alpha = 0.8, outlier.alpha = 0.6) +
    geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
    scale_fill_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
    scale_x_discrete(labels = SkinTypeLabels) +
    scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, 100)) +
    labs(
      title = "Patient Stability Within Clusters",
      subtitle = paste0("Median stability: ",
                       round(stability_summary$median_stability[stability_summary$skin_type == "LE"], 1),
                       "% (LE), ",
                       round(stability_summary$median_stability[stability_summary$skin_type == "NL"], 1),
                       "% (NL)"),
      x = "Skin Type",
      y = "Stability Within Cluster (%)",
      fill = "Skin Type"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),
      legend.position = "none",
      panel.grid.minor = element_blank()
    )
  
  figures$cluster_stability <- fig_cluster_stability
  
  # --------------------------------------------------------------------------
  # E. Top Taxa by Cluster
  # --------------------------------------------------------------------------
  
  message("Creating top taxa composition plot...")
  
  # Prepare top taxa data
  top_taxa_plot <- top_taxa_cluster %>%
    filter(!is.na(Genus)) %>%
    group_by(cluster) %>%
    slice_max(mean, n = 5) %>%
    ungroup() %>%
    mutate(
      cluster_label = paste("Cluster", cluster),
      taxa_short = case_when(
        grepl("Staphylococcus", bac_name) ~ paste0("Staphylococcus (", str_extract(taxa, "ASV\\d+"), ")"),
        grepl("Cutibacterium", bac_name) ~ paste0("Cutibacterium (", str_extract(taxa, "ASV\\d+"), ")"),
        grepl("Corynebacterium", bac_name) ~ paste0("Corynebacterium (", str_extract(taxa, "ASV\\d+"), ")"),
        grepl("Streptococcus", bac_name) ~ paste0("Streptococcus (", str_extract(taxa, "ASV\\d+"), ")"),
        TRUE ~ paste0(Genus, " (", str_extract(taxa, "ASV\\d+"), ")")
      ),
      mean_pct = mean * 100
    ) %>%
    arrange(cluster, -mean)
  
  fig_top_taxa <- top_taxa_plot %>%
    ggplot(aes(x = reorder_within(taxa_short, mean_pct, cluster_label), 
               y = mean_pct, fill = cluster_label)) +
    geom_col(alpha = 0.8) +
    scale_x_reordered() +
    scale_fill_manual(values = TLSS_clust_cols, name = "Cluster") +
    facet_wrap(~ cluster_label, scales = "free_x", nrow = 1) +
    labs(
      title = "Dominant Taxa by Microbiome Cluster",
      subtitle = "Cluster 1: Staphylococcus-dominated, Cluster 2: Cutibacterium-dominated, Cluster 3: Diverse",
      x = "Taxa (ASV)",
      y = "Mean Relative Abundance (%)"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      strip.text = element_text(face = "bold"),
      legend.position = "none",
      panel.grid.minor = element_blank()
    )
  
  figures$top_taxa <- fig_top_taxa
  
  # --------------------------------------------------------------------------
  # F. TLSS Trajectories by Cluster
  # --------------------------------------------------------------------------
  
  message("Creating TLSS trajectory plot...")
  
  # TLSS trajectories with model predictions
  fig_tlss_trajectories <- ggplot() +
    # Add observed data points
    # geom_point(data = tlss_longitudinal %>% mutate(cluster_label = paste("Cluster", cluster)), 
              # aes(x = visit_centered, y = total_tlss, color = factor(cluster)),
              # alpha = 0.6, size = 1.5) +
    # Add model predictions
    geom_line(data = tlss_predictions %>% mutate(cluster_label = paste("Cluster", cluster)), 
             aes(x = visit_centered, y = predicted_tlss, color = factor(cluster)),
             size = 1.2) +
    # Facet by period
    facet_wrap(~period, scales = "free_x", 
              labeller = labeller(period = c("flare" = "Flare Period", 
                                            "treatment" = "Treatment Period"))) +
    # Styling
    scale_color_manual(values = TLSS_clust_cols, name = "Microbiome\nCluster") +
    labs(
      title = "TLSS Trajectories by Microbiome Cluster",
      subtitle = "Cluster 1 shows steeper flare progression and faster treatment response",
      x = "Days from Period Start",
      y = "Total TLSS Score"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),
      legend.position = "bottom",
      strip.background = element_rect(fill = "white"),
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
  
  figures$tlss_trajectories <- fig_tlss_trajectories
  
  # --------------------------------------------------------------------------
  # G. Alpha Diversity Changes by Cluster
  # --------------------------------------------------------------------------
  
  message("Creating cluster-specific alpha diversity plot...")
  
  # Alpha diversity by cluster over time
  alpha_cluster_data <- df_alpha %>%
    filter(skin_type %in% c("LE", "NL")) %>%
    left_join(beta_kmeans, by = "sample") %>%
    filter(!is.na(cluster)) %>%
    mutate(
      visit_num = as.numeric(visit),
      cluster_label = paste("Cluster", cluster),
      study_period = factor(study_period, levels = c("flare", "treatment"))
    )
  
  fig_alpha_clusters <- alpha_cluster_data %>%
    ggplot(aes(x = visit_num, y = Shannon, color = skin_type, group = interaction(study_id, skin_type))) +
    geom_point(alpha = 0.5, size = 1) +
    geom_line(alpha = 0.3, linewidth = 0.6) +
    geom_smooth(aes(group = skin_type), method = "loess", se = FALSE, linewidth = 1.2) +
    geom_vline(xintercept = 5.5, linetype = "dashed", color = "gray50", alpha = 0.7) +
    facet_wrap(~ cluster_label, nrow = 1) +
    scale_color_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
    scale_x_continuous(breaks = c(1, 3, 5, 6, 8, 10), labels = c("V1", "V3", "V5", "V6", "V8", "V10")) +
    labs(
      title = "Alpha Diversity Changes by Microbiome Cluster",
      subtitle = "Cluster-dependent diversity patterns during flare and treatment",
      x = "Visit",
      y = "Shannon Diversity",
      color = "Skin Type"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),
      legend.position = "bottom",
      strip.text = element_text(size = 10, face = "bold"),
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    annotate("text", x = 3, y = max(alpha_cluster_data$Shannon, na.rm = TRUE) * 0.95, 
             label = "Flare", size = 3, color = "gray40") +
    annotate("text", x = 8, y = max(alpha_cluster_data$Shannon, na.rm = TRUE) * 0.95, 
             label = "Treatment", size = 3, color = "gray40")
  
  figures$alpha_clusters <- fig_alpha_clusters
  
  # --------------------------------------------------------------------------
  # H. Combined Main Figure Layout
  # --------------------------------------------------------------------------
  
  message("Creating main composite figure...")
  
  # Create a comprehensive 3x3 layout
  # Row 1: Alpha diversity overview, Beta clustering, Cluster correlations
  top_row <- plot_grid(
    fig_alpha_overview,
    fig_beta_clusters,
    fig_cluster_correlations,
    nrow = 1,
    rel_widths = c(1, 1.2, 1),
    labels = c("A", "B", "C"),
    label_size = 16,
    label_fontface = "bold"
  )
  
  # Row 2: Cluster stability, Top taxa
  middle_row <- plot_grid(
    fig_cluster_stability,
    fig_top_taxa,
    nrow = 1,
    rel_widths = c(0.8, 1.5),
    labels = c("D", "E"),
    label_size = 16,
    label_fontface = "bold"
  )
  
  # Row 3: TLSS trajectories and Alpha diversity by cluster
  bottom_row <- plot_grid(
    fig_tlss_trajectories,
    fig_alpha_clusters,
    nrow = 1,
    rel_widths = c(1, 1.2),
    labels = c("F", "G"),
    label_size = 16,
    label_fontface = "bold"
  )
  
  # Final layout
  main_figure <- plot_grid(
    top_row,
    middle_row,
    bottom_row,
    nrow = 3,
    rel_heights = c(1, 1, 1.1)
  )
  
  # Save the main composite figure
  ggsave(
    filename = file.path(out_dir, "Figure2_Microbiome_Clustering.png"),
    plot = main_figure,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
  
  # Save high-quality PDF version
  ggsave(
    filename = file.path(out_dir, "Figure2_Microbiome_Clustering.pdf"),
    plot = main_figure,
    width = width,
    height = height,
    device = cairo_pdf,
    bg = "white"
  )
  
  # Save individual components
  individual_plots <- list(
    "alpha_overview" = fig_alpha_overview,
    "beta_clusters" = fig_beta_clusters,
    "cluster_correlations" = fig_cluster_correlations,
    "cluster_stability" = fig_cluster_stability,
    "top_taxa" = fig_top_taxa,
    "tlss_trajectories" = fig_tlss_trajectories,
    "alpha_clusters" = fig_alpha_clusters
  )
  
  for (plot_name in names(individual_plots)) {
    ggsave(
      filename = file.path(out_dir, paste0("microbiome_clustering_", plot_name, ".png")),
      plot = individual_plots[[plot_name]],
      width = 10,
      height = 7,
      dpi = dpi,
      bg = "white"
    )
  }
  
  message("Microbiome clustering figure saved to: ", out_dir)
  message("Main figure: Figure2_Microbiome_Clustering.png")
  message("Individual components saved for supplementary materials")
  
  # Return all figures for further use
  figures$main_composite <- main_figure
  figures$individual_plots <- individual_plots
  
  return(figures)
}

# Main execution --------------------------------------------------------------

message("Starting Figure 2 generation...")

# Create the main microbiome clustering figure
microbiome_clustering_figures <- createMicrobiomeClusteringFigure(
  width = 16,  # Wide for comprehensive layout
  height = 12  # Tall to accommodate 3 rows
)

message("Figure 2 (Microbiome Clustering and Flare Progression) generation complete!")
message("Main figure saved as: ", file.path(fig_dir, "microbiome/Figure2_Microbiome_Clustering.png"))
message("PDF version saved as: ", file.path(fig_dir, "microbiome/Figure2_Microbiome_Clustering.pdf"))
message("Individual components saved in: ", file.path(fig_dir, "microbiome/"))

# Display summary statistics for the figure caption
# Replace the existing summary section with:
cat("\nFigure 2 Summary Statistics:\n")
cat("Samples in clustering analysis:", nrow(beta_kmeans), "\n")
cat("Number of microbiome clusters:", length(unique(beta_kmeans$cluster)), "\n")
cat("Patients with stability data:", nrow(cluster_stability), "\n")
cat("Median cluster stability (LE):", round(median(cluster_stability$stability[cluster_stability$skin_type == "LE"]) * 100, 1), "%\n")
cat("Median cluster stability (NL):", round(median(cluster_stability$stability[cluster_stability$skin_type == "NL"]) * 100, 1), "%\n")