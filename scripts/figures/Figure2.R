#-----------------------------------------------------------------------------
# FIGURE 1: 16S Taxa and Diversityy
#-----------------------------------------------------------------------------

#-----------------------------------------------------------------------------
# FIGURE 2: MICROBIOME DIVERSITY AND COMPOSITION
#-----------------------------------------------------------------------------
message("Generating Figure 2: Microbiome Diversity and Composition")

# Import required data
micro_alpha_models <- read_rds(file.path(tab_dir, "micro_alpha_models.rds"))
alpha_models_coefmat <- read_delim(file.path(tab_dir, "micro_alphadiv_modelcoefs.csv"))
micro_otu <- read_delim(file.path(tab_dir, "01_microbiome_preprocessed_otu.csv"))
micro_otu_genus <- read_delim(file.path(tab_dir, "01_microbiome_preprocessed_otu_Genus.csv"))
micro_taxa <- read_delim(file.path(tab_dir, "01_microbiome_preprocessed_taxa.csv"))

# Calculate alpha diversity for all metrics
micro_ps <- phyloseq::phyloseq(
  otu_table(column_to_rownames(micro_otu, "sample"), taxa_are_rows = FALSE),
  tax_table(as.matrix(column_to_rownames(micro_taxa, "ASV")))
)

alpha_div <- phyloseq::estimate_richness(micro_ps, measures = c("Observed", "Shannon", "Simpson"))
df_alpha <- alpha_div %>% 
  rownames_to_column("sample") %>%
  left_join(meta, by = "sample") %>%
  filter(study_period %in% c("flare", "treatment")) %>%
  pivot_longer(c("Observed", "Shannon", "Simpson"), names_to = "metric", values_to = "value")

# Alpha diversity boxplots by skin type
plt_shannon <- df_alpha %>%
  filter(metric == "Shannon", skin_type %in% c("LE", "NL")) %>%
  ggplot(aes(x = skin_type, y = value, fill = skin_type)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.3) +
  facet_wrap(~study_period) +
  scale_fill_manual(values = SkinTypeCols) +
  labs(title = "Shannon Diversity by Skin Type", x = NULL, y = "Shannon Diversity") +
  theme_minimal() +
  theme(legend.position = "none")

plt_simpson <- df_alpha %>%
  filter(metric == "Simpson", skin_type %in% c("LE", "NL")) %>%
  ggplot(aes(x = skin_type, y = value, fill = skin_type)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.3) +
  facet_wrap(~study_period) +
  scale_fill_manual(values = SkinTypeCols) +
  labs(title = "Simpson Diversity by Skin Type", x = NULL, y = "Simpson Diversity") +
  theme_minimal() +
  theme(legend.position = "none")

# Model effect plots
plt_shannon_effects <- sjPlot::plot_model(micro_alpha_models[["Shannon"]], show.values = TRUE, value.offset = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5, color = "grey50") +
  labs(title = "Effects on Shannon Diversity", x = "Effect Estimate", y = NULL) +
  theme_minimal()

plt_simpson_effects <- sjPlot::plot_model(micro_alpha_models[["Simpson"]], show.values = TRUE, value.offset = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5, color = "grey50") +
  labs(title = "Effects on Simpson Diversity", x = "Effect Estimate", y = NULL) +
  theme_minimal()

# Microbiome abundance analysis
# Get top 5 ASVs
top_asvs <- c("ASV1", "ASV2", "ASV4", "ASV5", "ASV11")

# Relative abundance calculation
micro_rel <- t(apply(micro_otu[,-1], 1, function(x) x/sum(x)))
colnames(micro_rel) <- colnames(micro_otu)[-1]
rownames(micro_rel) <- micro_otu$sample

# Extract top taxa data
top_taxa_data <- micro_rel[, top_asvs] %>%
  as.data.frame() %>%
  rownames_to_column("sample") %>%
  pivot_longer(cols = all_of(top_asvs), names_to = "taxa", values_to = "rel_abundance") %>%
  left_join(meta, by = "sample")

# Plot top taxa longitudinal patterns
plt_top_taxa <- top_taxa_data %>%
  filter(skin_type %in% c("LE", "NL")) %>%
  group_by(visit, skin_type, taxa) %>%
  summarize(median_abundance = median(rel_abundance, na.rm = TRUE), .groups = "drop") %>%
  ggplot(aes(x = visit, y = median_abundance, color = taxa, group = interaction(taxa, skin_type))) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  facet_wrap(~skin_type, ncol = 2, scales = "free_y") +
  labs(title = "Median Relative Abundance of Top Taxa", x = "Visit", y = "Relative Abundance") +
  theme_minimal() +
  theme(legend.position = "bottom")

# Plot taxa prevalence
plt_taxa_prevalence <- top_taxa_data %>%
  filter(rel_abundance > 0.01) %>%  # At least 1% abundance to count as present
  group_by(taxa, skin_type, study_period) %>%
  summarize(
    prevalence = n_distinct(study_id),
    mean_abundance = mean(rel_abundance),
    .groups = "drop"
  ) %>%
  ggplot(aes(x = reorder(taxa, prevalence), y = prevalence, fill = mean_abundance)) +
  geom_col() +
  facet_grid(study_period ~ skin_type) +
  scale_fill_viridis_c(name = "Mean Rel. Abundance") +
  labs(title = "Prevalence and Abundance of Top Taxa", x = "Taxa", y = "Number of Participants") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")

# Genus-level composition barplot
# Calculate genus-level abundances
genus_comp <- micro_otu_genus %>%
  column_to_rownames("sample") %>%
  t() %>%
  as.data.frame()

genus_rel <- t(apply(genus_comp, 1, function(x) x/sum(x)))
genus_rel_long <- genus_rel %>%
  as.data.frame() %>%
  rownames_to_column("genus") %>%
  pivot_longer(cols = -genus, names_to = "sample", values_to = "abundance") %>%
  left_join(meta, by = "sample")

# Get top genera
top_genera <- genus_rel_long %>%
  group_by(genus) %>%
  summarize(mean_abund = mean(abundance, na.rm = TRUE)) %>%
  arrange(desc(mean_abund)) %>%
  head(10) %>%
  pull(genus)

# Plot genus composition
plt_genus_comp <- genus_rel_long %>%
  filter(genus %in% top_genera, skin_type %in% c("LE", "NL")) %>%
  group_by(genus, visit, skin_type) %>%
  summarize(median_abundance = median(abundance, na.rm = TRUE), .groups = "drop") %>%
  ggplot(aes(x = visit, y = median_abundance, fill = genus)) +
  geom_bar(stat = "identity", position = "stack") +
  geom_vline(xintercept = 5.5, linetype = "dashed") +
  facet_wrap(~skin_type, ncol = 2) +
  labs(title = "Genus-Level Composition", x = "Visit", y = "Median Relative Abundance") +
  theme_minimal() +
  theme(legend.position = "right")

# Combine into Figure 2
# Layout the figure components
layout_fig2 <- "
AABB
CCDD
EEFF
GGGG
"

p_fig2 <- plt_shannon + plt_simpson + 
          plt_shannon_effects + plt_simpson_effects + 
          plt_top_taxa + plt_taxa_prevalence + 
          plt_genus_comp +
          plot_layout(design = layout_fig2) +
          plot_annotation(
            title = "Figure 2: Microbiome Diversity and Composition",
            tag_levels = 'A'
          ) & 
          theme(plot.tag = element_text(size = 12, face = "bold"))

ggsave(filename = file.path(fig_dir, "Fig2_Final.png"),
       p_fig2, width = 16, height = 20, bg = "white")