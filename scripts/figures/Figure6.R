#!/usr/bin/env Rscript

# =============================================================================
# Figure6.R
#
# This script generates a high-quality scientific figure with subplots that 
# supports the effect of ASV2 in relation to TLSS severity and gene expression
# in atopic dermatitis.
#
# Created: July 9, 2025
# =============================================================================

# -----------------------------------------------------------------------------
# Step 1: Setup and load libraries
# -----------------------------------------------------------------------------

# Load required libraries
library(tidyverse)
library(patchwork)
library(ggrepel)
library(pheatmap)
library(viridis)
library(cowplot)

# Source configuration file to get paths
source(file.path(here::here(), "/scripts/00_config.R"))
source(file.path(here::here(), "/scripts/figures/FigureFunctions.R"))

# Set up paths for input data and output figures
output_dir <- file.path(here::here(), "results/generated_figures")
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Set figure dimensions and resolution
fig_width <- 12
fig_height <- 10
fig_dpi <- 300

# -----------------------------------------------------------------------------
# Step 2: Load and process data
# -----------------------------------------------------------------------------

# Load ASV2-related data and differential expression results - direct output from RNAseq_Analysis.R
df_sig_genes_ASV2 <- read_delim(file.path(tab_dir, "micro", "ASV2_DESeq_res_sig.csv"))

# Load raw RNA-seq data (counts and preprocessed data) - direct output from RNAseq_Analysis.R
rna_counts <- read_delim(file.path(tab_dir, "01_rna_counts.csv"))
rna_preprocessed <- read_delim(file.path(tab_dir, "rna_seq", "rna_normalized.csv"))

# Load metadata
meta_general <- read_delim(file.path(tab_dir, "01_metadata_general.csv"))
meta_samples <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))

# Load gene information for mapping
gene_info <- read_delim(file.path(file_paths[["gene_list"]]))

# Load microbiome data if needed for ASV2 abundance
if (file.exists(file.path(tab_dir, "01_microbiome_preprocessed.rds"))) {
  micro <- readRDS(file.path(tab_dir, "01_microbiome_preprocessed.rds"))
}

# Add Gene Annotations 
df_sig_genes_ASV2 <- df_sig_genes_ASV2 %>% 
  left_join(gene_info, by = c("gene" = "ensembl_gene_id"))

# -----------------------------------------------------------------------------
# Step 3: Process and analyze data
# -----------------------------------------------------------------------------

# Process ASV2 differential expression data
high_tlss_genes <- df_sig_genes_ASV2 %>% 
  filter(tlss_group == "high_tlss") %>%
  arrange(padj)

low_tlss_genes <- df_sig_genes_ASV2 %>% 
  filter(tlss_group == "low_tlss") %>%
  arrange(padj)

# Get top DE genes for each group
top_high_tlss_genes <- high_tlss_genes %>% 
  slice_head(n = 20) %>%
  mutate(direction = ifelse(log2FoldChange > 0, "Upregulated", "Downregulated"))

top_low_tlss_genes <- low_tlss_genes %>% 
  slice_head(n = 20) %>%
  mutate(direction = ifelse(log2FoldChange > 0, "Upregulated", "Downregulated"))

# Summarize key inflammatory genes mentioned in the paper
inflammation_genes <- low_tlss_genes %>%
  filter(external_gene_name %in% c("CXCL1", "CXCL9", "CXCL10", "CXCL11", "DEFB4A", "DEFB4B", "CAMP"))

keratin_genes <- low_tlss_genes %>%
  filter(grepl("KRTAP", external_gene_name) | external_gene_name == "ADGRG7")

top_genes_for_heatmap <- df_sig_genes_ASV2 

# -----------------------------------------------------------------------------
# Step 4: Create subplots
# -----------------------------------------------------------------------------

# Subplot A: TLSS progression by microbiome cluster
# Load real TLSS progression data
if (file.exists(file.path(tab_dir, "micro", "tlss_predictions.csv"))) {

  tlss_model <- read_delim(file.path(tab_dir, "micro", "tlss_predictions.csv")) %>% 
    mutate(cluster = as.character(cluster))

  plt_a <- ggplot(tlss_model, aes(x = visit_centered, y = predicted_tlss, color = cluster, group = cluster)) +
    geom_line() + 
    labs(x = "Visit (Days)", y = "Total TLSS Score",
         title = "TLSS progression during flare period") +
    theme_minimal() +
    theme(legend.position = "right") + 
    facet_grid(~period)

} else {
  stop("TLSS progression data not found.")
}

# Subplot B: Species-level microbial composition for clusters
# Load real microbiome species composition data
if (file.exists(file.path(tab_dir, "micro", "micro_relabund.csv")) && file.exists(file.path(tab_dir, "micro", "beta_kmeans.csv"))) {
  micro_data_raw <- read_delim(file.path(tab_dir, "micro", "micro_relabund.csv")) %>% 
    pivot_longer(-sample, names_to = "ASV", values_to = "abundance") %>%
    left_join(read_delim(file.path(tab_dir, "micro", "beta_kmeans.csv")), by = "sample") %>% 
    left_join(meta_samples, by = "sample") %>%
    filter(skin_type == "LE" & study_period == "flare")

  # Calculate mean abundance for all ASVs per cluster
  micro_data_all <- micro_data_raw %>%
    group_by(ASV, cluster) %>% 
    summarize(mean_relabund = mean(abundance, na.rm = TRUE), .groups = 'drop')

  # Identify major ASVs (shown in plot)
  major_asvs <- micro_data_all %>% filter(mean_relabund > 0.03)

  # Calculate 'Other' for each cluster
  other_asv <- micro_data_all %>%
    filter(mean_relabund <= 0.03) %>%
    group_by(cluster) %>%
    summarize(mean_relabund = sum(mean_relabund, na.rm = TRUE), .groups = 'drop') %>%
    mutate(ASV = "Other")

  # Combine major ASVs and 'Other'
  micro_data <- bind_rows(major_asvs, other_asv)

  # Make "Other" always on the top 
  micro_data$ASV <- forcats::fct_relevel(micro_data$ASV, "Other")

  # Make the plot 
  plt_b <- ggplot(micro_data, aes(x = as.factor(cluster), y = mean_relabund, fill = ASV)) +
    geom_bar(stat = "identity", position = "stack") +
    scale_fill_viridis_d(name = "Species", option = "D") +
    labs(x = "Microbiome Cluster", y = "Relative Abundance",
         title = "Species-level composition by cluster") +
    theme_minimal() +
    theme(legend.position = "right") + 
    coord_flip()

} else {
  stop("Microbiome species composition data not found.")
}

# Subplot C: TLSS scores for high and low ASV2 concentration
# Merge TLSS from metadata with ASV2 abundance from micro_relabund.csv
if (file.exists(file.path(tab_dir, "micro", "micro_relabund.csv"))) {
  asv2_abund <- read_delim(file.path(tab_dir, "micro", "micro_relabund.csv")) %>%
    select(sample, ASV2)
  
  tlss_meta <- meta_samples %>% select(sample, total_tlss, skin_type, study_period) %>% 
    mutate(tlss_group = case_when(
      total_tlss > 5 ~ "high_tlss", 
      total_tlss <=5 ~ "low_tlss", 
      TRUE ~ NA
    ))

  # Merge and filter for LE skin and flare period
  asv2_tlss <- left_join(tlss_meta, asv2_abund, by = "sample") %>%
    filter(skin_type == "LE" & study_period == "flare" & !is.na(ASV2) & !is.na(total_tlss)) %>%
    mutate(asv_group = ifelse(ASV2 > 0.3, "high", "low"))

  plt_c <- ggplot(asv2_tlss, aes(x = asv_group, y = total_tlss, color = ASV2)) +
    geom_jitter(width = 0.1)+
    #scale_fill_manual(values = c("high" = "#E41A1C", "low" = "#4DAF4A"),
    #                  name = "ASV2 Abundance") +
    labs(x = "ASV2 Abundance", y = "TLSS Score",
         title = "TLSS scores by ASV2 abundance") +
    theme_minimal() +
    theme(legend.position = "right") + 
    facet_grid(~tlss_group)

} else {
  stop("ASV2 TLSS score data not found.")
}

# Subplot D: Volcano plot of DE genes (low TLSS group)
if (file.exists(file.path(tab_dir, "micro", "ASV2_DESeq_res_sig.csv"))) {
  volcano_data <- read_delim(file.path(tab_dir, "micro", "ASV2_DESeq_res_sig.csv")) %>% 
    left_join(gene_info, by = c("gene" = "ensembl_gene_id"))

  plt_d <- ggplot(volcano_data, aes(x = log2FoldChange, y = -log10(padj))) +
    geom_point(aes(color = padj < 0.05 & abs(log2FoldChange) > 1.5), size = 2, alpha = 0.7) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "darkgrey") +
    geom_vline(xintercept = c(-1.5, 1.5), linetype = "dashed", color = "darkgrey") +
    scale_color_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "grey50"),
                       name = "Significant") +
    geom_text_repel(
      data = volcano_data %>% 
        filter(padj < 0.01 & abs(log2FoldChange) > 2) %>%
        slice_head(n = 10),
      aes(label = external_gene_name),
      size = 3,
      box.padding = 0.5,
      max.overlaps = 15
    ) +
    labs(x = "log2 Fold Change (High ASV2 / Low ASV2)",
         y = "-log10 adjusted p-value",
         title = "Volcano plot: DE genes in low TLSS samples") +
    theme_minimal()
} else {
  stop("Volcano plot data not found.")
}
# Subplot E: Faceted expression of top 10 most significant genes by ASV2 group
# 1. Select top 10 genes by padj
plot_genes <- df_sig_genes_ASV2 %>% arrange(padj) %>% slice_head(n = 10)

# 2. Extract expression for these genes
expr_long <- rna_preprocessed %>%
  filter(gene %in% plot_genes$gene) %>%
  pivot_longer(-gene, names_to = "sample", values_to = "expression")

# 3. Add ASV2 abundance for each sample 
expr_long <- expr_long %>% 
  mutate(micro_sample = gsub("_RNA_", "_16S_", sample)) %>% 
  left_join(micro_data_raw[, c("sample", "ASV", "abundance")] %>% filter(ASV == "ASV2"), 
    by = c("micro_sample" = "sample")) %>% 
  left_join(gene_info, by = c("gene" = "ensembl_gene_id")) %>% 
  filter(!is.na(ASV)) %>%
  mutate(asv_group = ifelse(abundance > 0.25, "high_asv2", "low_asv2"))

# 4. Plot: expression (y) vs. asv_group (x), facet by gene
plt_e <- ggplot(expr_long, aes(x = asv_group, y = log2(expression), fill = asv_group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 0.5, alpha = 0.5) +
  facet_wrap(~external_gene_name, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = c("high_asv2" = "#E41A1C", "low_asv2" = "#4DAF4A")) +
  labs(x = "ASV2 Abundance Group", y = "Expression",
       title = "Expression of Top 10 DE Genes by ASV2 Group") +
  theme_minimal() +
  theme(legend.position = "none",
        strip.text = element_text(size = 8))

# -----------------------------------------------------------------------------
# Step 5: Combine subplots and save figure
# -----------------------------------------------------------------------------

# Arrange subplots using patchwork
final_plot <- (plt_a | plt_b) / (plt_c | plt_d) + 
  plot_layout(heights = c(1, 1.2)) +
  plot_annotation(
    title = "Effects of ASV2 on TLSS severity and gene expression",
    tag_levels = 'A'
  )

# Save the figure
ggsave(
  filename = file.path(output_dir, "Fig6_Final.png"),
  plot = final_plot,
  width = fig_width,
  height = fig_height,
  dpi = fig_dpi
)

# Save as PDF for publication
ggsave(
  filename = file.path(output_dir, "Fig6_Final.pdf"),
  plot = final_plot,
  width = fig_width,
  height = fig_height,
  device = cairo_pdf
)

# Print information about the saved figure
cat("Figure saved to:", file.path(output_dir, "Fig6_Final.png"), "\n")
cat("PDF version saved to:", file.path(output_dir, "Fig6_Final.pdf"), "\n")




