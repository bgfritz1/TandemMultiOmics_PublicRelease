#======================================================================
# FIGURE 6: Microbiome Clustering
#======================================================================
source(paste0(here::here(), "/scripts/00_config.R"))

# #Import the necessary data - GDPR Sensitive ---------------------------
# df_alpha <- read_delim(file.path(tab_dir, "micro", "df_alpha_diversity_inclmeta.csv"))
# beta_kmeans <- read_delim(file.path(tab_dir, "micro", "beta_kmeans.csv"))
# df_relabund <- read_delim(file.path(tab_dir, "micro", "micro_relabund.csv"))
# df_beta <- read_delim(file.path(tab_dir, "micro", "df_beta_diversity.csv"))
# asv_taxa <- read_delim(file.path(tab_dir, "01_microbiome_preprocessed_taxa.csv"))

# #Get dominant genera and relative abundance
# top_genus_sample <- df_relabund %>% 
#   pivot_longer(
#     starts_with("ASV"), names_to = "ASV", values_to = "rel_abund") %>% 
#   group_by(sample) %>% 
#   slice_max(rel_abund, n = 1) %>%
#   ungroup() %>% 
#   left_join(
#     asv_taxa,
#     by = "ASV"
#   ) %>%
#   select(sample, ASV, Genus, rel_abund)

# #Get the genera present as the top ASV at least 20 samples
# top_genera <- 
#   top_genus_sample %>% 
#     group_by(Genus) %>% 
#     tally() %>% 
#     arrange(desc(n)) %>% 
#     filter(n>20)

# top_genus_sample <- top_genus_sample %>% 
#   mutate(
#     top_genus = ifelse(Genus %in% top_genera$Genus, Genus, "Other")
#   )

# # Add beta diversity kmeans clusters, top genera and relabund
# df_alpha <- df_alpha %>% 
#   left_join(beta_kmeans, by = "sample") %>%
#   left_join(top_genus_sample, by = "sample")

# # Remove IDs from df_alpha 
# df_alpha_noIDs <- df_alpha %>% 
#   select(visit, visit_rel, study_period, skin_type, 
#   cluster, Observed, Shannon, Simpson, top_genus, rel_abund)

# # Ensure that the colnames of df_beta and df_alpha$sample are the sample
# if (!all(df_alpha$sample == df_beta$sample)) {
#   stop("ERROR: samples names from df_alpha$sample don't match df_beta$sample")
# }

# if (!all(df_beta$sample == colnames(df_beta)[-1])) {
#   stop("ERROR: samples names from df_alpha$sample don't match df_beta$sample")
# }

# #Remove IDs from beta div data
# df_beta_noIDs <- df_beta[,-1]
# colnames(df_beta_noIDs) <- NULL

# # Format the data for the alluvial plot
# df_alluvial_LE <- df_alpha %>% 
#   select(sample, study_id, skin_type, visit, cluster) %>%
#   filter(skin_type == "LE") %>% 
#   mutate(
#     visit = factor(visit, levels = sort(unique(visit))),
#     kmeans_clust = factor(cluster), 
#     anon_study = substr(vapply(study_id, digest::digest, FUN.VALUE = character(1), algo = "sha1"), 1, 12) # vectorized hash per study_id for anonymity
#   ) %>% 
#   select(!study_id)

# write_csv(df_alpha_noIDs, file.path(tab_dir, "micro", "df_alpha_noIDs.csv"))
# write_csv(df_beta_noIDs, file.path(tab_dir, "micro", "df_beta_noIDs.csv"))
# write_csv(df_alluvial_LE, file.path(tab_dir, "micro", "df_alluvial_LE.csv"))

#---------------------------------------------------------------------------------

#Import non GDPR data 

df_alpha_noIDs <- read_delim(file.path(tab_dir, "micro", "df_alpha_noIDs.csv"))
df_beta_noIDs <- read_delim(file.path(tab_dir, "micro", "df_beta_noIDs.csv"))
flow_data_LE <- read_delim(file.path(tab_dir, "micro", "df_alluvial_LE.csv"))
cluster_corr_data <- read_delim(file.path(tab_dir, "micro", "cluster_associations.csv"))
tlss_predictions <- read_delim(file.path(tab_dir, "micro", "tlss_predictions.csv"))

# Figure 6A -- ALpha diversity longitudinal  --------------------------------------

# Prepare alpha diversity data
alpha_plot_data <- df_alpha_noIDs %>%
  filter(skin_type %in% c("LE", "NL")) %>%
  mutate(
    visit_num = as.numeric(visit),
    study_period = factor(study_period, levels = c("flare", "treatment")),
    skin_type = factor(skin_type, levels = c("LE", "NL"))
  ) %>%
  mutate(cluster = factor(cluster))

fig_alpha_longit <- alpha_plot_data %>%
    ggplot(aes(x = visit_num, y = Shannon, color = skin_type)) +
    geom_jitter(size = 3, alpha = 0.3, width = 0.08) +   # Points for each visit
    geom_vline(xintercept = 5.5, linetype = "dashed", color = "black") + 
    geom_smooth(aes(group = skin_type), method = "loess", se = TRUE, linewidth = 1.2) +  # Separate trends for each skin type
    scale_color_manual(values = SkinTypeCols) + # Custom colors
    labs(
      title = "Alpha Diversity Over Visits",
      x = "Visit Number",
      y = "Shannon Diversity Index",
      color = "Skin Type"
    ) +
    theme_minimal(base_size = 14) +  # Clean theme
    theme(
      legend.position = "top",
      legend.title = element_text(size = 12),
      legend.text = element_text(size = 10),
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12)
    ) +
    scale_x_continuous(breaks = unique(alpha_plot_data$visit_num)) +  # Ensure all visits are shown
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))  # Adjust y-axis padding

# Figure 6B -- PCA clustering with Dominant Genus --------------------------------------

beta_matrix <- as.matrix(df_beta_noIDs)
beta_pcoa <- ape::pcoa(as.dist(beta_matrix))

# Calculate variance explained
var_explained <- beta_pcoa$values$Relative_eig
pc1_var <- round(var_explained[1] * 100, 1)
pc2_var <- round(var_explained[2] * 100, 1)

# Add pcoa data to alpha div data 
df_alpha_noIDs$beta_PC1 <- beta_pcoa$vectors[, 1]
df_alpha_noIDs$beta_PC2 <- beta_pcoa$vectors[, 2]

# PCA plot colored by top abundant genus
fig_pca_top_genus <- df_alpha_noIDs %>%
  filter(skin_type %in% c("LE", "NL")) %>%
  ggplot(aes(x = beta_PC1, y = beta_PC2, color = top_genus)) +
  geom_point(size = 2.5, alpha = 0.8) +
  #scale_color_manual(values = TLSS_clust_cols, name = "Top genus") +
  labs(
    title = "PCA Plot Colored by Dominant Genus",
    subtitle = "Each point represents a sample, colored by the most abundant genus",
    x = paste0("PC1 (", pc1_var, "%)"),
    y = paste0("PC2 (", pc2_var, "%)")
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),
    legend.position = "bottom",
    legend.box = "horizontal"
  ) +
  guides(
    color = guide_legend(override.aes = list(size = 3))
  )
  
# Figure 6C -- PCA clustering by k-means clusters  --------------------------------------

# Add var for controlling shapes 
df_alpha_noIDs <- df_alpha_noIDs %>%
  mutate(
    shape_group = case_when(
      skin_type == "LE" & study_period == "flare" ~ "LE_flare",
      skin_type == "LE" & study_period == "treatment" ~ "LE_treatment",
      skin_type == "NL" & study_period == "flare" ~ "NL_flare",
      skin_type == "NL" & study_period == "treatment" ~ "NL_treatment"
      ), 
    cluster = factor(cluster)
  ) 


fig_beta_clusters <- df_alpha_noIDs %>%
  filter(skin_type %in% c("LE", "NL")) %>%
  ggplot(aes(x = beta_PC1, y = beta_PC2, color = cluster, shape = shape_group)) +
  geom_point(size = 2.5, alpha = 0.8) +
  stat_ellipse(aes(group = cluster), level = 0.68, linetype = "dashed", alpha = 0.7) +
  scale_color_manual(values = TLSS_clust_cols, name = "Microbiome\nCluster") +
  scale_shape_manual(
    values = c(
      "LE_flare" = 16,      # closed circle
      "LE_treatment" = 1,   # open circle
      "NL_flare" = 17,      # closed triangle
      "NL_treatment" = 2    # open triangle
    ),
    labels = c(
      "LE_flare" = "Lesional Flare", 
      "LE_treatment" = "Lesional Treatment",
      "NL_flare" = "Non-lesional Flare",
      "NL_treatment" = "Non-lesional Treatment"
    )
  ) +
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
    shape = guide_legend(override.aes = list(size = 3), ncol = 2)
  )

# Figure 6D Alluvial plot -------------------------------------------

fig_flow_LE <- 
  flow_data_LE %>% 
    mutate(kmeans_clust = factor(kmeans_clust)) %>%
  ggplot(
         aes(x = visit, stratum = kmeans_clust, alluvium = anon_study, y = 1)) +
    ggalluvial::geom_flow(aes(fill = kmeans_clust, color = anon_study), alpha = 0.7, curve_type = "xspline", 
              width = 1/4, linewidth = 0.2, show.legend = FALSE) +
    ggalluvial::geom_stratum(aes(fill = kmeans_clust), 
                 linewidth = 0.8, alpha = 0.9) +
    #geom_text(stat = "stratum", aes(label = after_stat(kmeans_clust)),
    #          size = 3.5, fontface = "bold", color = "white") +
    # Use consistent color scheme from other plots
    scale_color_manual(values = setNames(rep("grey90", length(unique(flow_data_LE$anon_study))), unique(flow_data_LE$anon_study))) +
    scale_fill_manual(values = TLSS_clust_cols, 
                      name = "Microbiome\nCluster",
                      labels = paste("Cluster", 1:length(TLSS_clust_cols))) +
    # Add vertical line to separate flare and treatment periods
    geom_vline(xintercept = 5.5, linetype = "dashed", 
               color = "gray30", linewidth = 0.6, alpha = 0.8) +
    # Add period labels
    annotate("text", x = 3, y = max(as.numeric(flow_data_LE$anon_study)) * 1.05, 
             label = "Flare Period", 
             size = 3.5, fontface = "bold", color = "gray30") +
    annotate("text", x = 8, y = max(as.numeric(flow_data_LE$anon_study)) * 1.05, 
             label = "Treatment Period", 
             size = 3.5, fontface = "bold", color = "gray30") +
    # Labels and titles
    labs(
      title = paste0("Microbiome Cluster Stability: ", "LE", " Skin"),
      subtitle = "Individual patient trajectories across study visits",
      x = "Visit Number",
      y = "Patient ID"
    ) +      # Publication-ready theme
    theme_minimal(base_size = 12) +
    theme(
      # Title styling
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),

      # Axis styling
      axis.title.x = element_text(size = 12, face = "bold", margin = margin(t = 10)),
      axis.title.y = element_text(size = 12, face = "bold", margin = margin(r = 10)),
      axis.text.x = element_text(size = 10, color = "black"),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),

      # Legend styling
      legend.position = "bottom",
      legend.title = element_text(size = 11, face = "bold"),
      legend.text = element_text(size = 10),
      legend.key.size = unit(0.8, "cm"),
      legend.box.spacing = unit(0.5, "cm"),

      # Panel styling
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3),
      panel.border = element_rect(color = "gray80", fill = NA, linewidth = 0.5),

      # Plot margins
      plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")
    ) +
    # Adjust x-axis to show all visits clearly
    scale_x_discrete(expand = expansion(add = 0.5))

# Figure 6E Cluster Correlation Data -------------------------------------------

df_cluster_corr <-  cluster_corr_data %>%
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

fig_cluster_correlations <- df_cluster_corr  %>%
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

# Figure 6F TLSS trajectory by cluster -------------------------------------------

fig_tlss_trajectories <- ggplot() +
  # Add observed data points
  # geom_point(data = tlss_longitudinal %>% mutate(cluster_label = paste("Cluster", cluster)), 
            # aes(x = visit_centered, y = total_tlss, color = factor(cluster)),
            # alpha = 0.6, size = 1.5) +
  # Add model predictions
  geom_line(data = tlss_predictions %>% mutate(cluster_label = paste("Cluster", cluster)), 
           aes(x = visit_centered, y = predicted_tlss, color = factor(cluster)),
           linewidth = 1.2) +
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

# Figure 6G TLSS trajectory by cluster -------------------------------------------

# Alpha diversity by cluster over time
alpha_cluster_data <- df_alpha_noIDs %>%
  filter(skin_type %in% c("LE", "NL")) %>%
  filter(!is.na(cluster)) %>%
  mutate(
    visit_num = as.numeric(visit),
    cluster_label = paste("Cluster", cluster),
    study_period = factor(study_period, levels = c("flare", "treatment"))
  )

fig_alpha_clusters <- alpha_cluster_data %>%
  ggplot(aes(x = visit_num, y = Shannon, color = skin_type)) +
  geom_point(alpha = 0.2, size = 1) +
  #geom_line(alpha = 0.15, linewidth = 0.6) +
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

# Make the final figure ------------------------------------------ 

# Plot Layout
lay <- rbind(
  c(1,1,2,2),
  c(3,3,4,4),
  c(5,5,6,6), 
  c(7,7,7,7)
)

# Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

# List of Plots
g <- list(
  fig_alpha_longit,
  fig_pca_top_genus,
  fig_beta_clusters,
  fig_flow_LE, 
  fig_cluster_correlations,
  fig_tlss_trajectories,
  fig_alpha_clusters
)

p.final <- arrangeGrob(grobs=g, layout_matrix = lay)

main_figure <- as_ggplot(p.final) +
  cowplot::draw_plot_label(
    label = c("A", "B", "C", "D", "E", "F", "G"),
    size = 22,
    x = c(0, 0.5, 0, 0.5, 0, 0.5, 0),
    y = c(1, 1, 0.75, 0.75, 0.5, 0.5, 0.26)
  )

ggsave(filename = file.path(fig_dir, "Figure6_Manu_NoIDs.png"),
       main_figure, width = 15, height = 20, bg = "white")
  