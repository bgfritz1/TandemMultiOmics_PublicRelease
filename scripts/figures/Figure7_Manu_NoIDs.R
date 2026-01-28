#======================================================================
# FIGURE 7: AV2 vs TLSS
#======================================================================
source(paste0(here::here(), "/scripts/00_config.R"))


## Import GDPR Sensitive data -------------------------------------------------------------
#staph_abund <- read_delim(file.path(tab_dir, "micro", "micro_relabund.csv")) %>%
#  select(sample, ASV2, ASV3, ASV12, ASV8)
#
#meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv")) %>% 
#  select(sample, visit,visit_rel,skin_type, total_tlss, study_period)
#
#df_clust <- read_delim(file.path(tab_dir, "micro", "beta_kmeans.csv"))
#
#df_staph_abund <- staph_abund %>% 
#  left_join(df_clust, by = "sample") %>%
#  left_join(meta, by = "sample") %>% 
#  pivot_longer(c(starts_with("ASV")), names_to = "tax", values_to = "rel_abund")
#
#df_staph_abund_noIDS <- df_staph_abund %>% select(!sample)
#
## ASV12 abundance info 
#asv12_abund <- read_delim(file.path(tab_dir, "micro", "micro_relabund.csv")) %>%
#select(sample, ASV12)
#
#tlss_meta <- meta %>% select(sample, total_tlss, skin_type, study_period) %>% 
#  mutate(tlss_group = case_when(
#    total_tlss > 5 ~ "high_tlss", 
#    total_tlss <=5 ~ "low_tlss", 
#    TRUE ~ NA
#  ))
#
## Merge and filter for LE skin and flare period
#asv12_tlss <- left_join(tlss_meta, asv12_abund, by = "sample") %>%
#  filter(skin_type == "LE" & study_period == "flare" & !is.na(ASV12) & !is.na(total_tlss)) %>%
#  mutate(asv_group = ifelse(ASV12 > 0.3, "high", "low"))
#
#Use sample-level data to show boxplots and points for top taxa per cluster
#micro_relabund_full <- read_delim(file.path(tab_dir, "micro", "micro_relabund.csv"))
#
## Pivot to long format and join cluster and ASV name metadata
#top_taxa_samples <- micro_relabund_full %>%
#  pivot_longer(cols = starts_with("ASV"), names_to = "taxa", values_to = "rel_abund") %>%
#  left_join(df_clust, by = "sample") 
#
#
#top_taxa_samples_noID <- top_taxa_samples %>% select(!sample)
#
#write_csv(top_taxa_samples_noID, file.path(tab_dir, "micro", "top_taxa_samples_noID.csv"))
#write_csv(df_staph_abund_noIDS, file.path(tab_dir, "micro", "df_staph_abund_noIDs.csv"))
#write_csv(asv12_tlss %>% select(!sample), file.path(tab_dir, "micro", "asv12abundance_noIDs.csv"))

#--------------------------------------------------------------------------------------------
# Import the data 
df_sig_genes_ASV12 <- read_delim(file.path(tab_dir, "micro", "ASV12_DESeq_res_sig.csv"))
top_taxa_cluster <- read_delim(file.path(tab_dir, "micro", "top_taxa_cluster.csv"))
df_staph_abund_noIDs <- read_delim(file.path(tab_dir, "micro", "df_staph_abund_noIDs.csv"))
gene_info <- read_delim("data/20240522_AllGenes.csv")
asv12_tlss <- read_delim(file.path(tab_dir, "micro", "asv12abundance_noIDs.csv"))
volcano_data <- read_delim(file.path(tab_dir, "micro", "ASV12_DESeq_res.csv")) %>% 
    left_join(gene_info, by = c("gene" = "ensembl_gene_id"))

top_taxa_samples <- read_delim(file.path(tab_dir, "micro", "top_taxa_samples_noID.csv"))


# Rename important ASVs based on BLAST results 
top_taxa_cluster <- top_taxa_cluster %>% 
  mutate(
    bac_name = case_when(
      taxa == "ASV2" ~ "S. epidermidis/capitis/caprae (ASV2)",
      taxa == "ASV3" ~ "S. capitis/caprae (ASV3)", 
      taxa == "ASV8" ~ "S. hominis (ASV8)",
      taxa == "ASV12" ~ "S. aureus (ASV12)"
    )
  )

# Manual color scale for manuscript (colorblind-friendly distinct colors)
bac_cols <- c(
  "S. epidermidis/capitis/caprae (ASV2)" = "#1F78B4",
  "S. capitis/caprae (ASV3)" = "#33A02C",
  "S. hominis (ASV8)" = "#6A3D9A",
  "S. aureus (ASV12)" = "#E31A1C"
)

# Genus color scale for Fig 7A (colorblind-friendly, manuscript-ready)
genus_cols <- c(
  "Staphylococcus" = "#1F78B4",
  "Cutibacterium" = "#33A02C",
  "Corynebacterium" = "#B15928",
  "Streptococcus" = "#FF7F00", 
  "Rhodococcus" = "#984EA3"
)

# Figure 7A - Dominant Taxa By Cluster -----------------------------------------------------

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
    mean_pct = mean * 100,
    sd_pct = sd * 100,
    ymin = pmax(mean_pct - sd_pct, 0),
    ymax = mean_pct + sd_pct
  ) %>%
  arrange(cluster, -mean)

top_taxa_samples <- top_taxa_samples %>% 
  left_join(top_taxa_plot %>% select(taxa, cluster, taxa_short, Genus, mean_pct), by = c("taxa", "cluster")) %>%
  filter(!is.na(taxa_short)) %>%
  mutate(rel_pct = rel_abund * 100,
         cluster_label = paste("Cluster", cluster))


fig_top_taxa <- top_taxa_samples %>%
  ggplot(aes(x = reorder_within(taxa_short, mean_pct, cluster_label), y = rel_pct, fill = Genus)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.9, width = 0.7) +
  geom_jitter(width = 0.15, size = 0.7, alpha = 0.5, aes(color = Genus), show.legend = FALSE) +
  scale_x_reordered() +
  scale_fill_manual(values = genus_cols, name = "Genus", na.value = "grey70") +
  scale_color_manual(values = genus_cols, guide = "none") +
  facet_wrap(~ cluster_label, scales = "free_x", nrow = 1) +
  labs(
    title = "Dominant Taxa by Microbiome Cluster",
    subtitle = "Cluster 1: Staphylococcus-dominated, Cluster 2: Cutibacterium-dominated, Cluster 3: Diverse",
    x = "Taxa (ASV)",
    y = "Relative Abundance (%)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

# Figure 7B - Staph ASVs abundance between clusters 

fig_staph_asv_abund_cluster <- df_staph_abund_noIDs %>%
  left_join(
    top_taxa_cluster %>%
      select(taxa, bac_name) %>%
      distinct(),
    by = c("tax" = "taxa")
  ) %>%
  filter(skin_type %in% c("LE") & study_period == "flare") %>%
  ggplot(aes(
    x = rel_abund,
    y = bac_name,
    fill = bac_name, 
    color = bac_name
  )) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    linewidth = 0.4, 
    alpha = 0.5
  ) +
  geom_jitter(width = 0.0, height = 0.08, alpha = 0.5) + 
  facet_wrap(~ cluster, ncol = 1) +
  scale_fill_manual(values = bac_cols, name = "Species", na.value = "grey70") +
  scale_color_manual(values = bac_cols, guide = "none") +
  scale_x_continuous(
    labels = scales::percent_format(accuracy = 1),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  labs(
    x = "Relative abundance",
    y = "Skin type", 
    title = "Staphylococcus ASVs by Cluster"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold")
  )


# Figure 7C - S. species by skin type

fig_staph_asv_abund_skin_type <- df_staph_abund_noIDs %>%
  left_join(
    top_taxa_cluster %>%
      select(taxa, bac_name) %>%
      distinct(),
    by = c("tax" = "taxa")
  ) %>%
  filter(
    skin_type %in% c("LE", "NL"), study_period == "flare", 
    cluster == 1) %>%
  ggplot(aes(
    x = rel_abund,
    y = skin_type,
    fill = bac_name, 
    color = bac_name
  )) +
  geom_jitter(width = 0.0, height = 0.08, alpha = 0.5) + 
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    linewidth = 0.4, 
    alpha = 0.5
  ) +
  facet_wrap(~ bac_name, ncol = 1) +
  scale_fill_manual(values = bac_cols, name = "Species") +
  scale_color_manual(values = bac_cols, guide = "none") + 
  scale_x_continuous(
    labels = scales::percent_format(accuracy = 1),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  labs(
    x = "Relative abundance",
    y = "Skin type", 
    title = "Staphylococcus ASVs by Skin Type (Cluster 1)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    legend.position = c(0.8, 0.94),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold")
  )

# Combine 7B and /C into a single figure (with shared legend) for plotting 


#Format the asv figs 
legend <- ggdraw(cowplot::get_legend(fig_staph_asv_abund_cluster))

fig7BC_grid <- 
cowplot::plot_grid(
  fig_staph_asv_abund_cluster + theme(legend.position = "none"), 
  fig_staph_asv_abund_skin_type + theme(legend.position = "none"), ncol = 2)

fig7BC_incl_legend <- cowplot::plot_grid(fig7BC_grid, legend, rel_heights = c(0.95, 0.05), nrow = 2)


# Fig 7C  ASV12 vs TLSS  --------------------------------------------------------



plt_asv12_vs_tlss <- ggplot(asv12_tlss, aes(x = asv_group, y = total_tlss, color = ASV12)) +
  geom_jitter(width = 0.1)+
  #scale_fill_manual(values = c("high" = "#E41A1C", "low" = "#4DAF4A"),
  #                  name = "ASV12 Abundance") +
  labs(x = "ASV12 Abundance", y = "TLSS Score",
       title = "TLSS scores by ASV12 abundance") +
  theme_minimal() +
  theme(legend.position = "right", 
  plot.title = element_text(size = 14, face = "bold", hjust = 0.5)) + 
  facet_grid(~tlss_group)


# Fig 7D  ASV12 vs TLSS --------------------------------------------------------------

sig_cut <- 0.05
lfc_cut <- 1.5
 
volcano_data <- volcano_data %>%
  mutate(is_sig = !is.na(padj) & padj < sig_cut & !is.na(log2FoldChange) & abs(log2FoldChange) > lfc_cut)

plt_asv12_volcano <- 
  ggplot(volcano_data, aes(x = log2FoldChange, y = -log10(padj))) +
    geom_point(data = volcano_data, aes(color = "not_sig"), size = 1.5, alpha = 0.5) +
    geom_point(data = filter(volcano_data, is_sig), aes(color = "sig"), size = 2.6, alpha = 0.9) +
    geom_hline(yintercept = -log10(sig_cut), linetype = "dashed", color = "darkgrey") +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "darkgrey") +
    scale_color_manual(values = c("sig" = "#E41A1C", "not_sig" = "grey70"),
                       name = "Significant",
                       labels = c("Significant", "Not significant")) +
    geom_text_repel(
      data = volcano_data %>% filter(is_sig & !is.na(external_gene_name)),
      aes(label = external_gene_name),
      size = 2.5,
      box.padding = 0.25,
      max.overlaps = 10000,
      force = 1
    ) +
    labs(x = "log2 Fold Change (High ASV12 / Low ASV12)",
         y = "-log10 adjusted p-value",
         title = "DE genes associated with ASV12") +
    theme_minimal() +
    theme(
     legend.title = element_blank(), 
     plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
    ) +
    xlim(c(-6,6))


# Make the final figure ------------------------------------------ 

# Plot Layout
lay <- rbind(
  c(1,1,1,1),
  c(2,2,2,2),
  c(2,2,2,2), 
  c(3,3,4,4)
)

# Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

# List of Plots
g <- list(
  fig_top_taxa + margin,
  fig7BC_incl_legend,
  plt_asv12_vs_tlss + margin,
  plt_asv12_volcano + margin
)

p.final <- arrangeGrob(grobs=g, layout_matrix = lay)

main_figure <- as_ggplot(p.final) +
   cowplot::draw_plot_label(
     label = c("A", "B", "C", "D", "E"),
     size = 22,
     x = c(0, 0, 0.5, 0.5, 0),
     y = c(1, 0.76,0.76, 0.25, 0.25)
   )

ggsave(filename = file.path(fig_dir, "Figure7_Manu_NoIDs.png"),
       main_figure, width = 15, height = 20, bg = "white")