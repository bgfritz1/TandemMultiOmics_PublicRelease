## ---------------------------------------
##
## Script name: XX_GenerateFigures.R
##
## Purpose of script: 
## This script consolidates all the code to generate figures 
## into a single script. 
##
## Re-factored with ChatGPT
##
## Author: Blaine Fritz
##
## Date Created: 2024-09-17
##
## Email: bgfritz@sund.ku.dk
##
## ---------------------------------------

# Setup ------------------------------------------------------------------------

# Clear workspace
rm(list = ls())

# Configure directories, load libraries and base functions
source(file.path(here::here(), "/scripts/00_config.R"))

# Check that output directories exist and create them if necessary
checkOutputDir()

# Utility functions ------------------------------------------------------------

generate_heatmap <- function(data, column_title, name, cluster_cols = FALSE, 
                             cluster_rows = FALSE, row_clust_method = "ward.D2", 
                             fontsize = 8, color_scheme = c("#56B1F7", "#FEE08B", "#D73027"), 
                             split_rows = NULL, num_breaks = 10, show_heatmap_legend = TRUE) {
  max_value <- max(data, na.rm = TRUE)
  
  # Create evenly spaced breakpoints for better color resolution
  break_points <- seq(0, max_value, length.out = num_breaks)
  
  # Adjust the color scheme to match the number of breakpoints
  # Interpolate the color palette to match the number of breaks
  color_function <- circlize::colorRamp2(break_points, grDevices::colorRampPalette(color_scheme)(num_breaks))
  
  ComplexHeatmap::Heatmap(as.matrix(data), 
                          column_title = column_title, 
                          name = name,
                          cluster_columns = cluster_cols, 
                          cluster_rows = cluster_rows, 
                          clustering_method_rows = row_clust_method, 
                          row_names_gp = gpar(fontsize = fontsize), 
                          column_names_gp = gpar(fontsize = fontsize), 
                          col = color_function,
                          show_heatmap_legend = show_heatmap_legend,
                          split = split_rows)
}


save_plot_as_pdf <- function(plot, filename, width = 8, height = 5) {
  pdf(file.path(fig_dir, filename), width = width, height = height)
  if (inherits(plot, "gg")) { #if ggplot
    print(plot)
  } else { #if heatmap 
    draw(plot)
  }
  dev.off()
}

generate_pca_plot <- function(pca_result, title, legend_labels, skin_type_colors, fig_padding = 10) {
  biplot(pca_result, colby = "skin_type", shape = "study_period", lab = "",
         colkey = skin_type_colors, legendPosition = "bottom", pointSize = 0.5) +
    scale_color_manual(labels = paste("<span style='color:", legend_labels$colors, "'>", 
                                      legend_labels$labels, "</span>"), 
                       values = skin_type_colors, guide = "none") +
    labs(title = title) +
    theme(axis.text = element_text(size = 14),
          axis.title = element_text(size = 14),
          legend.position = "bottom", legend.box = "horizontal", 
          legend.margin = margin(), legend.spacing.x = unit(1.0, 'pt'),
          legend.text = element_markdown(size = 14), legend.title = element_text(size = 14, vjust = 1),
          plot.margin = margin(t = fig_padding / 5, l = fig_padding / 5, 
                               r = fig_padding / 5, b = fig_padding / 5, unit = "pt")) +  
    guides(color = guide_legend(nrow = 6, override.aes = list(shape = NA), keywidth = unit(0, "pt")),
           shape = guide_legend(nrow = 3))
}

# Get metadata 
df_meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv")) %>% column_to_rownames("sample")

#-------------------------------------------------------------------------------
#  Import Data -----------------------------------------------------------------
#-------------------------------------------------------------------------------

df_easi_total = read_delim(file.path(tab_dir, "01_df_easi_total.csv")) %>% column_to_rownames("study_id")
df_easi_region = read_delim(file.path(tab_dir, "01_df_easi_region.csv")) %>% column_to_rownames("study_id")
df_tlss_total = read_delim(file.path(tab_dir, "01_df_tlss_total.csv")) %>% column_to_rownames("study_id")
df_tlss_region = read_delim(file.path(tab_dir, "01_df_tlss_region.csv")) %>% column_to_rownames("study_id")


#-------------------------------------------------------------------------------
#  EASI and TLSS Heatmaps-------------------------------------------------------
#-------------------------------------------------------------------------------

generate_heatmaps <- function(metric, df_total, df_region) {
  # Make total heatmap
  total_hmap <- generate_heatmap(df_total, paste0(metric, " Total"), paste0(metric, " Total"))

  # Extract region names
  groups <- unique(stringr::str_extract(colnames(df_region), "_\\w+_"))

  # Calculate clustering from all regions
  row_clusters <- dist(df_region)
  row_hclust <- hclust(row_clusters, method = "ward.D2")

  # Make a heatmap for each region
  region_hmap_list <- lapply(groups, function(x) {
    df <- df_region[, grepl(x, colnames(df_region))]
    generate_heatmap(df, x, x, cluster_rows = as.dendrogram(row_hclust), split = 3, show_heatmap_legend = FALSE)
  })

  # Combine Regions into single heatmap
  region_hmap <- Reduce("+", region_hmap_list)

  # Make Combined, total + region heatmap 
  combined_hmap <- region_hmap + total_hmap

  #Return
  out <- list("total" = total_hmap, "region" = region_hmap, "combined" = combined_hmap, "dend" = row_hclust)
}

# Make the heatmaps 
heatmaps <- list (
  tlss  = generate_heatmaps("tlss", df_total = df_tlss_total, df_region = df_tlss_region),
  easi = generate_heatmaps("easi", df_total = df_easi_total, df_region = df_easi_region)
)

# Save them to PDF ----------------------

metrics <- c("tlss", "easi")
categories <- c("total", "region", "combined")

# Loop to save all plots
for (metric in metrics) {
  for (category in categories) {
    save_plot_as_pdf(
      heatmaps[[metric]][[category]], 
      paste0("plt_hmap_", metric, "_", category, ".pdf")
    )
  }
}

#-------------------------------------------------------------------------------
#  POEM Heatmaps ---------------------------------------------------------------
#-------------------------------------------------------------------------------

df_poem <- read_delim(file.path(tab_dir, "01_df_poem.csv")) %>% column_to_rownames("study_id")
plt_hmap_poem <- generate_heatmap(df_poem, "POEM", "POEM Score", cluster_rows = TRUE)
save_plot_as_pdf(plt_hmap_poem, "plt_hmap_poem.pdf")

#-------------------------------------------------------------------------------
#  Itch Heatmaps ---------------------------------------------------------------
#-------------------------------------------------------------------------------

df_itch <- read_delim(file.path(tab_dir, "01_df_itch.csv")) %>% column_to_rownames("study_id")
plt_hmap_itch <- generate_heatmap(df_itch, "Itch", "Itch Score", cluster_rows = TRUE)
save_plot_as_pdf(plt_hmap_itch, "plt_hmap_itch.pdf")

#-------------------------------------------------------------------------------
#  TLSS vs. Time ---------------------------------------------------------------
#-------------------------------------------------------------------------------

plt_tlss_time <- df_tlss_total %>% 
  rownames_to_column("study_id") %>%
  pivot_longer(cols = !study_id, names_to = c("var", "day"), names_sep = "_total_", values_to = "tlss") %>% 
  mutate(day = factor(day, levels = c(1:10))) %>% 
  ggplot(aes(x = day, y = tlss)) +
  geom_jitter(width = 0.1, size = 1, alpha = 0.7) +
  geom_boxplot(width = 0.5, alpha = 0.5, color = "#3d3d3d", outlier.shape = NA) + 
  geom_vline(xintercept = 5.5, linetype = "dashed") +
  labs(title = "TLSS Distribution by Day", x = "Day", y = "Total TLSS")

save_plot_as_pdf(plt_tlss_time, "plt_tlss_time.pdf")

#-------------------------------------------------------------------------------
# Severity Correlation - TLSS/EASI/POEM/ITCH
#-------------------------------------------------------------------------------

list_corr_severity <- 
  lapply(c("flare", "treatment"), function(x){
    df <- df_meta %>%
      select(study_period, skin_type, visit, pos_itch, easi, total_tlss,
             matches("tlss_*"), matches("easi_")) %>%
      filter(skin_type == "LE" & study_period == x) %>% 
      mutate(visit = as.numeric(visit)) %>%
      select(where(is.numeric))
    
    # Compute the correlation matrix
    cor(df, use = "pairwise.complete.obs")
    
  })


# Export the plots 

pdf(file.path(fig_dir, "plt_cor_severity_flare.pdf"), width = 5, height = 5)
corrplot::corrplot(list_corr_severity[[1]], method = "circle", diag = T, type = "upper", title = "Correlation - Flare", tl.col = "black", 
                   addrect = 3, rect.col = "red", rect.lwd = 5,
                   mar=c(0,0,1,0),
                   number.cex=0.3 #http://stackoverflow.com/a/14754408/54964
)
dev.off()

pdf(file.path(fig_dir, "plt_cor_severity_treat.pdf"), width = 5, height = 5)
corrplot::corrplot(list_corr_severity[[2]], method = "circle", diag = T, type = "upper", title = "Correlation - Treat", tl.col = "black", 
                   addrect = 3, rect.col = "red", rect.lwd = 5,
                   mar=c(0,0,1,0),
                   number.cex=0.3 #http://stackoverflow.com/a/14754408/54964
)
dev.off() 

#-------------------------------------------------------------------------------
# Overlap EASI/TLSS/POEM/ITCH
#-------------------------------------------------------------------------------

#Extract the dendograms from the heatmaps 
hmap_dends <- lapply(list(
  "tlss" = heatmaps[["tlss"]]$dend,
  "easi" = heatmaps[["easi"]]$dend,
  "poem" = plt_hmap_poem,
  "itch" = plt_hmap_itch
), function(x) { 
  if(class(x) == "hclust"){ 
    return(as.dendrogram(x))
  } else if (inherits(x, "Heatmap")) {
    plt <- draw(x)
    return(row_dend(plt)) 
    } 
  })


dend_plots <- 
lapply(seq_along(hmap_dends), function(x){
  name <- names(hmap_dends)[x]
  
  factoextra::fviz_dend(x = hmap_dends[[x]], cex = 0.8, lwd = 0.8, k = 3,
                        main = name,
                        # Manually selected colors
                        k_colors = c("red", "green3", "blue"),
                        rect = TRUE, 
                        rect_border = "gray", 
                        rect_fill = FALSE)
})

plt_dendo_groups <- 
cowplot::plot_grid(plotlist = dend_plots, nrow = 4, ncol = 1)


df_clusters <- lapply(hmap_dends, function(x){
  hclusts <- as.hclust(x)
  cutree_obj <- cutree(hclusts, k = 3)
  return(tibble(
    "study_id" = names(cutree_obj),
    "cluster" = cutree_obj)
  )
}) %>% bind_rows(, .id = "type") %>%
  pivot_wider(values_from = cluster, names_from = type) %>%
  #From looking at the heatmaps, I'll specify the clusters 
  #TLSS: 1: High Severity, 2: Medium severity, 3: Low severity
  #EASI: 1: Medium Severity, 2: Low Severity, 3: High Severity 
  #POEM: 1: Low, 2:Medium, 3: High Severity
  #ITCH: 1: Severe, 2: Medium, 3: Low 
  mutate(
    tlss = case_match(tlss,
       1 ~ 1,
       2 ~ 2,
       3 ~ 3
    ),
    easi = case_match(easi,
       3 ~ 1,
       1 ~ 2,
       2 ~ 3
    ),
    poem = case_match(poem,
       3 ~ 1,
       2 ~ 2,
       1 ~ 3
    ),
    itch = case_match(itch,
       1 ~ 1,
       2 ~ 2,
       3 ~ 3)
  )


# Use coehens kappa to compare whether the clusters are consistent. 
# For example: Is the "severe" TLSS cluster consistent with being in the "severe" 
#              itch cluster, etc. 

library(psych)

# Assuming your dataframe is called df with columns: tlss, easi, poem, itch
metrics <- c("tlss", "easi", "poem", "itch")

# Initialize an empty matrix to store the kappa values
kappa_matrix <- matrix(NA, ncol = length(metrics), nrow = length(metrics))
colnames(kappa_matrix) <- metrics
rownames(kappa_matrix) <- metrics

# Loop through pairs of metrics and calculate Cohen's Kappa
for(i in 1:length(metrics)) {
  for(j in 1:length(metrics)) {
    if (i != j) {
      # Only calculate Kappa for different metrics
      kappa_matrix[i, j] <- cohen.kappa(as.matrix(df_clusters[, c(metrics[i], metrics[j])]))$kappa
    } else {
      kappa_matrix[i, j] <- NA  # No need to calculate Kappa for the same metric
    }
  }
}

# Print the kappa matrix
print(kappa_matrix)


colnames(kappa_matrix) <- metrics
rownames(kappa_matrix) <- metrics

library(reshape2)
# Reshape the kappa matrix for plotting
melted_kappa <- melt(kappa_matrix)

# Plot the heatmap and add Kappa values as text
plt_corr_severitygroups<-
ggplot(data = melted_kappa, aes(x = Var1, y = Var2, fill = value)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", midpoint = 0, 
                       limit = c(-1, 1), space = "Lab", name="Cohen's Kappa") +
  geom_text(aes(label = round(value, 2)), color = "black", size = 4) +  # Add Kappa values on the plot
  theme_minimal() +
  coord_fixed() +
  labs(x = "Severity Metric", y = "Severity Metric") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom")

pdf(file.path(fig_dir, "plt_severity_groups.pdf"))
plt_corr_severitygroups
dev.off()

pdf(file.path(fig_dir, "plt_dendo_groups.pdf"), width = 5, height = 7)
plt_dendo_groups
dev.off()

#-------------------------------------------------------------------------------
# PCAs -------------------------------------------------------------------------
#-------------------------------------------------------------------------------

# Legend labels and colors
legend_labels <- list(labels = c("LE" = "Lesional AD", "NL" = "Non-lesional AD", "SK"= "Healthy Control"),
                      colors = c("LE" = '#d01816', "NL" = '#13c0be', "SK" = '#5fc000'))

# RNA PCA ----------------------------------------------------------------------

df_rna <- read_delim(file.path(tab_dir, "01_rna_preprocessed.csv"))

df_rna_vst <- DESeq2::varianceStabilizingTransformation(as.matrix(df_rna[,-1]))
pca_rna <- PCAtools::pca(df_rna_vst, metadata = df_meta[colnames(df_rna_vst),])

plt_pca_rna <- generate_pca_plot(pca_rna, "RNA", legend_labels, SkinTypeCols)
save_plot_as_pdf(plt_pca_rna, "plt_pca_rna.pdf")

# Microbiome PCA  --------------------------------------------------------------

df_micro <- read_delim(file.path(tab_dir, "01_microbiome_preprocessed_otu.csv"))

micro_rclr <- vegan::decostand(df_micro[,-1], method = "rclr")
rownames(micro_rclr) <- df_micro$sample
pca_micro <- PCAtools::pca(t(micro_rclr), metadata = df_meta[rownames(micro_rclr),])

plt_pca_micro <- generate_pca_plot(pca_micro, "Microbiome (16S)", legend_labels, SkinTypeCols)
save_plot_as_pdf(plt_pca_micro, "plt_pca_micro.pdf")

# Lipid PCA --------------------------------------------------------------

df_lipid <- read_delim(file.path(tab_dir, "01_lipid_preprocessed.csv"))

df_lipid_rclr <- vegan::decostand(t(df_lipid[,-1]), method = "rclr") %>% t()
rownames(df_lipid_rclr) <- df_lipid$feature
pca_lipid <- PCAtools::pca(df_lipid_rclr, metadata = df_meta[colnames(df_lipid_rclr),])

plt_pca_lipid <- generate_pca_plot(pca_lipid, "Lipid", legend_labels, SkinTypeCols)
save_plot_as_pdf(plt_pca_lipid, "plt_pca_lipid.pdf")

# NMF PCA --------------------------------------------------------------

df_nmf <- read_delim(file.path(tab_dir, "01_nmf_preprocessed.csv"))

df_nmf_scale <- scale(df_nmf[,-1])
rownames(df_nmf_scale) <- df_nmf$Study_ID
pca_nmf <- PCAtools::pca(t(df_nmf_scale), metadata = df_meta[rownames(df_nmf_scale),])

plt_pca_nmf <- generate_pca_plot(pca_nmf, "NMF", legend_labels, SkinTypeCols)
save_plot_as_pdf(plt_pca_nmf, "plt_pca_nmf.pdf")

# Cyto PCA ---------------------------------------

df_cyto <- read_delim(file.path(tab_dir, "01_cyto_preprocessed.csv"))

df_cyto_scale <- scale(df_cyto[,-1])
rownames(df_cyto_scale) <- df_cyto$sample
pca_cyto <- PCAtools::pca(t(df_cyto_scale), metadata = df_meta[rownames(df_cyto_scale),])

plt_pca_cyto <- generate_pca_plot(pca_cyto, "cyto", legend_labels, SkinTypeCols)
save_plot_as_pdf(plt_pca_cyto, "plt_pca_cyto.pdf")


#-------------------------------------------------------------------------------
# Venn diagrams ----------------------------------------------------------------
#-------------------------------------------------------------------------------

generate_venndiagram <- function(data, visits, label_size=2, set_size=2, name){
  
  feat_list <- lapply(visits, function(x){
    data %>% 
      filter(visit == x) %>% 
      pull(feature)
  })
  
  names(feat_list) <- file.path("Day_", visits)
  
  
  ggplotify::as.ggplot(ggVennDiagram(feat_list, label_size = label_size, 
                                     set_size = set_size) + 
                         theme(legend.position = "none",
                               plot.margin = margin(0,5,0,5,"mm"))+
                         labs(title = name))
}


# RNA --------------------------------------------------------------------------

de_rna <- read_delim(file.path(tab_dir, "02_SigFeatures_rna.csv"))

venn_rna_flare <- generate_venndiagram(de_rna, c("01","03","05"), name = "RNA - Flare")
venn_rna_treat <- generate_venndiagram(de_rna, c("06","08","10"), name = "RNA - Treat") 

save_plot_as_pdf(venn_rna_flare, "plt_venn_rna_flare.pdf")
save_plot_as_pdf(venn_rna_treat, "plt_venn_rna_treat.pdf")

# Micro --------------------------------------------------------------------------

de_micro <- read_delim(file.path(tab_dir, "02_SigFeatures_micro.csv"))

venn_micro_flare <- generate_venndiagram(de_micro, c("01","03","05"), name = "Microbiome - Flare") 
venn_micro_treat <- generate_venndiagram(de_micro, c("06","08","10"), name = "Microbiome - Treat") 

save_plot_as_pdf(venn_micro_flare, "plt_venn_micro_flare.pdf")
save_plot_as_pdf(venn_micro_treat, "plt_venn_micro_treat.pdf")

# Lipid --------------------------------------------------------------------------

de_lipid <- read_delim(file.path(tab_dir, "02_SigFeatures_lipid.csv"))

venn_lipid_flare <- generate_venndiagram(de_lipid, c("01","03","05"), name = "Lipid - Flare") 
venn_lipid_treat <- generate_venndiagram(de_lipid, c("06","08","10"), name = "Lipid - Treat") 

save_plot_as_pdf(venn_lipid_flare, "plt_venn_lipid_flare.pdf")
save_plot_as_pdf(venn_lipid_treat, "plt_venn_lipid_treat.pdf")

# Cyto -------------------------------------------------------------------------

de_cyto <- read_delim(file.path(tab_dir, "02_SigFeatures_cyto.csv"))

venn_cyto_flare <- generate_venndiagram(de_cyto, c("01","03","05"), name = "Cytokine - Flare") 
venn_cyto_treat <- generate_venndiagram(de_cyto, c("06","08","10"), name = "Cytokine - Treat") 

save_plot_as_pdf(venn_cyto_flare, "plt_venn_cyto_flare.pdf")
save_plot_as_pdf(venn_cyto_treat, "plt_venn_cyto_treat.pdf")

# NMF- -------------------------------------------------------------------------

de_nmf <- read_delim(file.path(tab_dir, "02_SigFeatures_nmf.csv"))

venn_nmf_flare <- generate_venndiagram(de_nmf, c("01","03","05"), name = "NMF - Flare") 
venn_nmf_treat <- generate_venndiagram(de_nmf, c("06","08","10"), name = "NMF - Treat") 

save_plot_as_pdf(venn_nmf_flare, "plt_venn_nmf_flare.pdf")
save_plot_as_pdf(venn_nmf_treat, "plt_venn_nmf_treat.pdf")

# Bracken-----------------------------------------------------------------------

de_bracken <- read_delim(file.path(tab_dir, "02_SigFeatures_bracken.csv"))

venn_bracken_flare <- generate_venndiagram(de_bracken, c("01","03","05"), name = "Microbiome (Bracken) - Flare") 
venn_bracken_treat <- generate_venndiagram(de_bracken, c("06","08","10"), name = "Microbiome (Bracken) - Treat") 

save_plot_as_pdf(venn_bracken_flare, "plt_venn_bracken_flare.pdf")
save_plot_as_pdf(venn_bracken_treat, "plt_venn_bracken_treat.pdf")


#-------------------------------------------------------------------------------
# Longitudinal Patterns---------------------------------------------------------
#-------------------------------------------------------------------------------

# Get longituindal group for each feature
df_feature_groups <- read_delim(file.path(tab_dir, "03_LongitudinalFeatureGroups.csv"))

# Get DE data for log reduction
list_feats <- list(
  "rna" = read_delim(file.path(tab_dir, "02_SigFeatures_rna_all.csv")),
  "micro"  = read_delim(file.path(tab_dir, "02_SigFeatures_micro_all.csv")),
  "lipid" = read_delim(file.path(tab_dir, "02_SigFeatures_lipid_all.csv")),
  "cytokine"  = read_delim(file.path(tab_dir, "02_SigFeatures_cyto_all.csv")),
  "nmf" = read_delim(file.path(tab_dir, "02_SigFeatures_nmf_all.csv")),
  "bracken" = read_delim(file.path(tab_dir, "02_SigFeatures_bracken_all.csv"))
)


df_list_feats <- 
  lapply(list_feats, function(x){ #Get only important cols
    df <- x[,colnames(x) %in% c("visit", "feature", "log2FoldChange","estimate", "padj")] %>% 
      rename(any_of(c(estimate = "log2FoldChange")))
  }) %>%
  bind_rows(.id = "type") %>% 
  group_by(visit, feature) %>% 
  left_join(df_feature_groups, by = c("feature"), relationship = "many-to-many")%>%
  filter(visit %in% c("01","03","05"))%>%

#####################
##### REMOVING NAS FOR NOW BUT NEED TO FIX THE UNDERLYING PROBlem
##########################
filter(!is.na(group)) #the removes 50 features


plt_flarepatterns<- 
  lapply(unique(df_list_feats$group), function(x){
    
    nice_names <- c("early_persistent" = "Early Persistent",
                    "early_transient" = "Early Transient",
                    "late_transient" = "Late Transient",
                    "middle_persistent" = "Middle Persistent",
                    "middle_transient" = "Middle Transient",
                    "late_persistent" = "Late Persistent"
    )
    
    print(x)
    print(nice_names[[x]])
    
    df_list_feats <- df_list_feats %>% 
      filter(abs(estimate) < 10)
    
    plt_up = df_list_feats %>% 
      filter(group == x) %>%
      mutate(visit = file.path("Visit ", visit))%>%
      ggplot(aes(x=visit, y = estimate))+
      #geom_boxplot()+
      geom_smooth(method = "loess", se = TRUE, aes(group = dir, color = dir))+
      geom_hline(yintercept=0)+
      geom_hline(yintercept=c(-1,1), linetype="dashed")+
      ylim(-2.5,2.5)+
      labs(y = "log2FoldChange", x = "Visit", title = nice_names[[x]])+
      theme(legend.position = "none",
            plot.margin = margin(0,10,0,40, "mm"),
            #plot.title = element_blank(),
            axis.title.x = element_blank())
    
    return(plt_up)
  })

names(plt_flarepatterns) <- unique(df_list_feats$group)

plt_flarepatterns_all<-
  cowplot::plot_grid(plotlist=plt_flarepatterns[c(1,2,4,5,3,6)], 
                     ncol = 1,
                     labels = c(
                       "Potential\nPersistent\n(Early)",
                       "Potential\nPersistent\n(Mid)",
                       "Potential\nPersistent\n(Late)",
                       "Transient\n(Early)",
                       "Transient\n(Mid)",
                       "Transient\n(Late)"),
                     align = "vh")

pdf(file.path(fig_dir,"plt_longitudinalpatterns.pdf"), width = 3.8, height = 7.75)
plt_flarepatterns_all
dev.off()


#-------------------------------------------------------------------------------
# GO enrichment 
#-------------------------------------------------------------------------------

df_GOrna_flare <- read_delim(file.path(tab_dir, "03_rna_GOenrich_flare.csv"))
df_GOrna_treat <- read_delim(file.path(tab_dir, "03_rna_GOenrich_treat.csv"))

# Enrichment plots - Flare 

enrich_plots_flare <- df_GOrna_flare %>% 
  select(group, direction, pathway, genes_of_interest_in_pathway, p_val) %>% 
  group_by(group, direction) %>% 
  arrange(p_val) %>% 
  slice_min(p_val, n = 5) %>% 
  mutate(pathway_ordered = fct_reorder(pathway, -log10(p_val)))

enrich_plots_treat <- df_GOrna_treat %>% 
  select(group, direction, pathway, genes_of_interest_in_pathway, p_val) %>% 
  group_by(group, direction) %>% 
  arrange(p_val) %>% 
  slice_min(p_val, n = 5) %>% 
  mutate(pathway_ordered = fct_reorder(pathway, -log10(p_val)))

enrich_plt_flare <- enrich_plots_flare %>% 
  mutate(group = gsub("_", "\n", group)) %>%
  ggplot(aes(x = -log10(p_val), y = pathway_ordered, fill = direction))+
  geom_bar(stat = "identity")+
  facet_grid(group ~ . , scales = "free", space = "free")+
  labs(title = "RNA - Enriched Pathways - Flare")

enrich_plt_treat <- enrich_plots_treat %>% 
  mutate(group = gsub("_", "\n", group)) %>%
  ggplot(aes(x = -log10(p_val), y = pathway_ordered, fill = direction))+
  geom_bar(stat = "identity")+
  scale_y_discrete(labels = function(x) str_wrap(x, width = 10)) +
  facet_grid(group ~ . , scales = "free", space = "free")+
  labs(title = "RNA - Enriched Pathways - Flare")


pdf(file.path(fig_dir, "plt_GOTreat.pdf"), width = 15, height = 10)
enrich_plt_treat
dev.off()

pdf(file.path(fig_dir, "plt_GOFlare.pdf"),width = 15, height = 10)
enrich_plt_flare
dev.off()

#-------------------------------------------------------------------------------
# Cytokine Plots
#-------------------------------------------------------------------------------

df_cytokine <- read_delim(file.path(tab_dir, "02_SigFeatures_cyto_all.csv"))

plt_cyto_log2FC <- df_cytokine %>% 
  select(visit, feature, estimate, conf.low, conf.high, padj) %>% 
  ggplot(aes(x = visit, y = estimate)) +
  geom_point() +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = 0.2) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 5.5, linetype = "dashed")+
  geom_text(data = . %>% filter(padj < 0.05), aes(label = "*", y = conf.high + 0.05*conf.high), vjust = -0.5) +  
  # Free y axis and dynamically set limits for each facet
  facet_wrap(~ feature, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)), limits = function(x) c(min(0, min(x)), max(x))) +
  theme_minimal() +
  labs(x = "Visit", y = "Log2FoldChange", title = "Log2FoldChange (LE-NL) by Cytokine",
       caption = "* represents significant difference in cytokine concentration between LE and NL skin") +
  theme(strip.text = element_text(size = 12, face = "bold"))

pdf(file.path(fig_dir, "plt_cyto_log2FC.pdf"), width = 11, height = 8)
plt_cyto_log2FC 
dev.off()


plt_cyto_groups_flare <- df_cytokine  %>% 
  filter(visit %in% c("01","02","03","04","05"))%>%
  ggplot(aes(x=feature, y = estimate, shape = visit))+
  geom_point(size = 1)+
  geom_hline(yintercept = 0)+
  geom_hline(yintercept = c(-1,1), linetype = "dashed")+
  scale_y_continuous(limits = c(-5,5), breaks = scales::pretty_breaks(n=8))+
  labs(y = "Log2FoldChange: LE-NL", x = "Cytokine",
       title = "Persistent Cytokine Effects - Flare")+
  theme(axis.text = element_markdown(size = 8, angle = 45, hjust = 1),
        axis.title = element_markdown(size = 8),
        title = element_markdown(size = 8)) 


pdf(file.path(fig_dir, "plt_sig_cyto_flare.pdf"), width = 6, height = 4)
plt_cyto_groups_flare
dev.off()


plt_cyto_groups_treat <- df_cytokine  %>% 
  filter(visit %in% c("06","07","08","09","10"))%>%
  ggplot(aes(x=feature, y = estimate, shape = visit))+
  geom_point(size = 1)+
  geom_hline(yintercept = 0)+
  geom_hline(yintercept = c(-1,1), linetype = "dashed")+
  scale_y_continuous(limits = c(-5,5), breaks = scales::pretty_breaks(n=8))+
  labs(y = "Log2FoldChange: LE-NL", x = "Cytokine",
       title = "Persistent Cytokine Effects - Treatment")+
  theme(axis.text = element_markdown(size = 8, angle = 45, hjust = 1),
        axis.title = element_markdown(size = 8),
        title = element_markdown(size = 8)) 


pdf(file.path(fig_dir, "plt_sig_cyto_treat.pdf"), width = 6, height = 4)
plt_cyto_groups_treat
dev.off()

#-------------------------------------------------------------------------------
# Lipids 
#-------------------------------------------------------------------------------

df_lipid <- read_delim(file.path(tab_dir, "02_SigFeatures_lipidSpecies.csv"))

# For easier interpretation - look at lipid types 


plt_LipidSpecies_groups_flare <- df_lipid %>% 
  #left_join(df_feature_groups, by = c("dir", "feature")) %>%
  filter(visit %in% c("01","02","03","04","05")) %>% 
  mutate(feature = gsub("_lipidtype", "", feature)) %>%
  ggplot(aes(x=fct_reorder(feature, estimate), y = estimate, shape = visit))+
  geom_point()+
  geom_hline(yintercept = 0)+
  geom_hline(yintercept = c(-1,1), linetype = "dashed")+
  labs(y = "Mean log2FoldChange: LE-NL", x = "Lipid Type",
       title = "Change in Lipid Species - Flare")


ggsave(file.path(fig_dir, "plt_sig_LipidSpecies_Flare.pdf"), plt_LipidSpecies_groups_flare,  width = 6, height = 2)

plt_LipidSpecies_groups_treat <- df_lipid %>% 
  #left_join(df_feature_groups, by = c("dir", "feature")) %>%
  filter(visit %in% c("06","07","08","09","10")) %>% 
  mutate(feature = gsub("_lipidtype", "", feature)) %>%
  ggplot(aes(x=fct_reorder(feature, estimate), y = estimate, shape = visit))+
  geom_point()+
  geom_hline(yintercept = 0)+
  geom_hline(yintercept = c(-1,1), linetype = "dashed")+
  labs(y = "Mean log2FoldChange: LE-NL", x = "Lipid Type",
       title = "Change in Lipid Species - Treatment")


ggsave(file.path(fig_dir, "plt_sig_LipidSpecies_Treat.pdf"), plt_LipidSpecies_groups_treat, width = 6, height = 2)



# Lipid Ratios 

# Data


lipid <- importLipid(file_paths[["lipid"]]) %>% column_to_rownames("feature")
lipid_classes <- readxl::read_excel(file_paths[["lipid"]], sheet="lipid data") 


plt_lipidratios <- function(grepl_1, grepl_2){
  cer_1 <- lipid_classes %>% 
    filter(grepl(grepl_1, lipid_classes$`SwissLipids Name`)) %>% pull(feature)
  
  cer_2 <- lipid_classes %>% 
    filter(grepl(grepl_2, lipid_classes$`SwissLipids Name`)) %>% pull(feature)
  
  df1 <- colSums(lipid[cer_1,])
  df2 <-colSums(lipid[cer_2,])
  
  df_3 <- rbind(cer_1 = df1, cer_2 = df2) %>% data.frame(.) %>% 
    rownames_to_column("type") %>% 
    pivot_longer(!type, names_to = "sample", values_to = "pmol") %>% 
    separate_wider_delim(sample, delim = "_", names = c(NA, "study_id", "visit", 
                                                        NA, "skin_type")) %>% 
    group_by(visit, study_id, skin_type) %>% 
    spread(key = type, val = pmol) %>% 
    mutate(ratio = cer_1 / cer_2) 
  
  ggplot(df_3, aes(x=visit, y = ratio, color = skin_type))+
    geom_boxplot(width = 0.5, outlier.shape = NA)#+
  #geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha = 0.5)
  
}

plt1<-
  plt_lipidratios(grepl_1 = "Ceramide \\(d18:1", grepl_2 = "Ceramide \\(d20:1")

plt2<-
  plt_lipidratios(grepl_1 = "Ceramide \\(d17:0", grepl_2 = "Ceramide \\(d18:0")

plt3<-
  plt_lipidratios(grepl_1 = "Ceramide \\(d17:1", grepl_2 = "Ceramide \\(d18:1")

plt_lipid_ratios <- 
  cowplot::plot_grid(plt1, plt2+ylim(0,2), plt3, ncol = 1,
                     labels = c("CER[S]-(d18:1)/CER[S]-(d20:1)",
                                "CER[DS]-(d17:0)/CER[DS]-(d18:0)",
                                "CER[S]-(d17:1)/CER[S]-(d18:1)"))


pdf(file.path(fig_dir, "plt_LipidRatios.pdf"), width = 8, height = 8)
plt_lipid_ratios
dev.off()    



#======================= Export all plots to a single pdf for easier printing 

pdf(file.path(fig_dir, "plt_AllPlots.pdf"))
heatmaps[["tlss"]]$region
heatmaps[["tlss"]]$total
heatmaps[["tlss"]]$final
heatmaps[["easi"]]$region
heatmaps[["easi"]]$total
heatmaps[["easi"]]$final
plt_hmap_poem
plt_hmap_itch
corrplot::corrplot(list_corr_severity[[1]], method = "circle", diag = T, type = "upper", title = "Correlation - flare", tl.col = "black", 
                   addrect = 3, rect.col = "red", rect.lwd = 5,
                   mar=c(0,0,1,0),
                   number.cex=0.3 #http://stackoverflow.com/a/14754408/54964
)
corrplot::corrplot(list_corr_severity[[2]], method = "circle", diag = T, type = "upper", title = "Correlation - treat", tl.col = "black", 
                   addrect = 3, rect.col = "red", rect.lwd = 5,
                   mar=c(0,0,1,0)# http://stackoverflow.com/a/14754408/54964
)
plt_tlss_time
plt_pca_rna
plt_pca_micro
plt_pca_lipid
plt_pca_nmf
plt_pca_cyto
venn_rna_flare
venn_rna_treat
venn_micro_flare
venn_micro_treat
venn_lipid_flare
venn_lipid_treat
venn_cyto_flare
venn_cyto_treat
venn_nmf_flare
venn_nmf_treat
venn_bracken_flare
venn_bracken_treat
plt_flarepatterns
plt_flarepatterns_all
plt_cyto_log2FC
plt_cyto_groups_flare
plt_cyto_groups_treat
plt_LipidSpecies_groups_flare
plt_LipidSpecies_groups_treat
plt_lipid_ratios
dev.off()


#-------------------------------------------------------------------------------
#  Make Figure 1 ---------------------------------------------------------------
#-------------------------------------------------------------------------------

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
  plt_tlss_time,
  grid.grabExpr(draw(plt_hmap_itch)),
  grid.grabExpr(draw(plt_hmap_poem))
)

#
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


#-------------------------------------------------------------------------------
#  Make Figure 5: RNA Longituindal Patterns ------------------------------------
#-------------------------------------------------------------------------------

# Plot of DE features per day 
plt_rna_n_de <- 
de_rna %>%
  group_by(visit) %>%
  mutate(period = case_when(
    as.numeric(visit)<=5 ~ "flare",
    as.numeric(visit)>5 ~ "treatment"
    )) %>%  
  ggplot(aes(x = visit, fill = period)) +
    geom_bar() +
    #facet_wrap(~period, scales = "free", ncol = 1) +
    theme_minimal() +
    theme(legend.position = "bottom") +
    labs(x = "Visit", y = "# of DE Genes", title = " Number of DE features \n(LE vs. NL)") +
    scale_fill_brewer(palette = "Set1") +
    theme(axis.text.x = element_text(angle=65, vjust=0.6)) +
    coord_flip()

# Format the Longitudinal Patterns Plots 

plt_flarepatterns_format <- lapply(plt_flarepatterns, function(x) {

  x + theme( plot.margin = margin(0, 0, 0, 0, "cm"), 
              legend.text=element_markdown(size=3),
              legend.title = element_text(size = 3),
              axis.text = element_markdown(size = 7, angle = 45),
              axis.title = element_markdown(size = 7),
              strip.text = element_text(size = 3))
})

# Set up Fig 5 layout 

lay <- rbind(
  c(1,1,4),
  c(2,5,5),
  c(3,5,5)
)

g  <- list(
  plt_pca_rna + 
    theme(plot.margin = margin(0, 100, 0, 25, unit = "pt"),
          plot.title = element_blank(),
          legend.position = "right", 
          legend.title = element_text(size = 7),
          legend.text = element_markdown(size = 7),
          legend.box = "vertical",  # arrange legend in vertical order
          #legend.direction = "vertical") # orientate items in the legend vertically
          axis.text.x = element_text(size = 7),
          axis.text.y = element_text(size = 7),
          axis.title = element_text(size = 7),
          strip.text = element_text(size = 7))+
      guides(color = guide_legend(nrow = 6, override.aes = list(shape = NA), keywidth = unit(0, "pt")),
      shape = guide_legend(override.aes = list(size = 4))),
  venn_rna_flare, 
  venn_rna_treat,
  plt_rna_n_de,
  cowplot::plot_grid(plotlist = plt_flarepatterns_format, ncol = 2)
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

ggsave(filename = file.path(fig_dir, "Fig5_Final.png"),
p, width = 10, height = 10, bg = "white")



#-------------------------------------------------------------------------------
#  Make Figure 6: Cytokine and NMF Plots    ------------------------------------
#-------------------------------------------------------------------------------

# Cytokines --------------------------------------------------------------------

#Cytokines by Skin Type 
cyto_long <- read_delim(file.path(tab_dir, "01_cyto_preprocessed.csv")) %>% 
  pivot_longer(!sample, names_to = "cytokine", values_to = "concentration") %>% 
  mutate(log2_conc = log2(concentration)) %>% 
  left_join(df_meta %>% rownames_to_column("sample"), by = "sample")

# Transform the 'cyto' data frame and calculate median and IQR
cyto_summary <- cyto_long %>%
  group_by(cytokine, visit, skin_type) %>%
  summarize(
    median = median(concentration),
    lower = quantile(concentration, 0.25),
    upper = quantile(concentration, 0.75),
    .groups = "drop"
  )

# Plot the data with line and point plot
plt_cytokines <- 
ggplot(cyto_summary, aes(x = factor(visit), y = median, color = skin_type, group = skin_type)) +
  # Highlight flare and treatment periods
  annotate("rect", xmin = 0.5, xmax = 5.5, ymin = -Inf, ymax = Inf, fill = "red", alpha = 0.1) +
  annotate("rect", xmin = 5.5, xmax = 10.5, ymin = -Inf, ymax = Inf, fill = "blue", alpha = 0.1) +
  geom_line(linewidth = 1) +
  geom_point(size = 3, shape = 21, fill = "white") +
  geom_vline(xintercept = 5.5, linetype = "dashed")+
  # Use IQR for error bars
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, size = 0.5) +
  facet_wrap(~ cytokine, scales = "free_y") +
  scale_color_brewer(palette = "Set1") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(size = 12, face = "bold"),
    legend.position = "top"
  ) +
  labs(
    x = "Visit",
    y = "Median Concentration",
    color = "Skin Type",
    title = "Cytokine Concentration Across Visits",
    subtitle = "Visits 1-5 (Flare) and Visits 6-10 (Treatment)"
  ) +
  # Add custom annotation to identify the highlighted areas
  geom_text(x = 1, y = Inf-1, label = "Flare", color = "red", size = 4, hjust = 0, vjust = 2, inherit.aes = FALSE, data = cyto_summary %>% filter(cytokine == "IL-18") %>% distinct(cytokine)) +
  geom_text(x = 6, y = Inf-1, label = "Treatment", color = "blue", size = 4, hjust = 0, vjust = 2, inherit.aes = FALSE, data = cyto_summary %>% filter(cytokine == "IL-18") %>% distinct(cytokine))



# Cytokine Expression Difference Heatmap  -----------------------

# Calculate LE-NL paired differences for each patient, visit, and cytokine

paired_diffs <- cyto_long %>%
  filter(skin_type %in% c("LE", "NL")) %>%
  group_by(study_id, visit, cytokine) %>%
  filter(n() == 2) %>% # Ensure both LE and NL samples exist
  summarize(
    diff_LE_NL = log2_conc[skin_type == "LE"] - log2_conc[skin_type == "NL"],
    study_period = first(study_period),
    .groups = "drop"
  )

# Function to create a summary heatmap of all cytokines
create_cytokine_heatmap <- function() {
  # Calculate mean log2 fold change for each cytokine and visit
  heatmap_data <- paired_diffs %>%
    group_by(cytokine, visit) %>%
    summarize(
      mean_diff = mean(diff_LE_NL, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Create the heatmap
  ggplot(heatmap_data, aes(x = factor(visit), y = cytokine, fill = mean_diff)) +
    geom_tile() +
    scale_fill_gradient2(
      low = "blue", high = "red", mid = "white",
      midpoint = 0, limit = c(-4, 4), space = "Lab",
      name = "log2(LE/NL)"
    ) +
    geom_vline(xintercept = 5.5, linetype = "dashed") +
    theme_minimal() +
    labs(
      title = "Cytokine Expression Differences (LE vs NL)",
      x = "Visit",
      y = "Cytokine"
    ) +
    theme(
      axis.text.y = element_text(size = 10),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}

plt_cytokine_heatmap <- create_cytokine_heatmap()

# NMF -------------------------------------------------------------------------------

# Create longitudinal NMF plot similar to plt_cytokines
# First, reshape the data to long format for easier plotting

# Reshape NMF data to long format
nmf_long <- df_nmf %>%
  # Extract visit and skin_type from Study_ID
  separate_wider_delim(
    Study_ID, 
    delim = "_", 
    names = c(NA, "study_id", "visit", NA, "skin_type")
    ) %>%
  # Convert visit to factor for proper ordering
  mutate(
    visit = factor(visit, levels = c("01", "02", "03", "04", "05", "06", "07", "08", "09", "10")),
    visit_num = as.numeric(visit),
    # Add period label for annotation
    period_label = case_when(
      visit_num <= 5 ~ "Flare",
      visit_num > 5 ~ "Treatment"
    ),
    period_label = factor(period_label, levels = c("Flare", "Treatment"))
  ) %>%
  # Reshape data from wide to long format
  pivot_longer(
    cols = ends_with("_corrected"),
    names_to = "nmf_component",
    values_to = "concentration"
  ) %>%
  # Clean up component names for better labels
  mutate(
    nmf_component = str_replace(nmf_component, "_corrected", "")
  )

# Calculate summary statistics by group
nmf_summary <- nmf_long %>%
  group_by(nmf_component, visit, skin_type) %>%
  summarize(
    median = median(concentration, na.rm = TRUE),
    lower = quantile(concentration, 0.25, na.rm = TRUE),
    upper = quantile(concentration, 0.75, na.rm = TRUE),
    mean = mean(concentration, na.rm = TRUE),
    sd = sd(concentration, na.rm = TRUE),
    se = sd / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

# Create the plot
plt_nmf <- ggplot(nmf_summary, aes(x = visit, y = median, color = skin_type, group = skin_type)) +
  # Highlight flare and treatment periods with background colors
  annotate("rect", xmin = 0.5, xmax = 5.5, ymin = -Inf, ymax = Inf, fill = "red", alpha = 0.1) +
  annotate("rect", xmin = 5.5, xmax = 10.5, ymin = -Inf, ymax = Inf, fill = "blue", alpha = 0.1) +
  # Add lines connecting medians
  geom_line(size = 1) +
  # Add points for medians
  geom_point(size = 3, shape = 21, fill = "white") +
  # Add error bars showing IQR
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, size = 0.5) +
  # Add vertical line separating flare and treatment
  geom_vline(xintercept = 5.5, linetype = "dashed") +
  # Create separate panel for each NMF component
  facet_wrap(~ nmf_component, scales = "free_y", ncol = 2) +
  # Use the same color scheme as your other plots
  scale_color_manual(values = SkinTypeCols) +
  # Apply consistent theme with your other plots
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(size = 12, face = "bold"),
    legend.position = "top",
    panel.grid.minor = element_blank(),
    panel.spacing = unit(1, "lines")
  ) +
  # Add informative labels
  labs(
    x = "Visit",
    y = "Concentration (AU)",
    color = "Skin Type",
    title = "Natural Moisturizing Factor Components Across Visits",
    subtitle = "Visits 1-5 (Flare) and Visits 6-10 (Treatment)",
    caption = "Points represent median values; error bars show interquartile range (25th-75th percentile)"
  ) +
  # Add custom annotations to identify the highlighted areas
  annotate("text", x = 2, y = Inf, label = "Flare Period", color = "red", 
           vjust = 2, hjust = 0.5, size = 4, fontface = "bold") +
  annotate("text", x = 8, y = Inf, label = "Treatment Period", color = "blue", 
           vjust = 2, hjust = 0.5, size = 4, fontface = "bold")

# Save the plot
ggsave(file.path(fig_dir, "plt_nmf_longitudinal.pdf"), 
       plt_nmf, width = 12, height = 8, dpi = 300)
ggsave(file.path(fig_dir, "plt_nmf_longitudinal.png"), 
       plt_nmf, width = 12, height = 8, dpi = 300)


#NMF Heatmap

nmf_paired <- nmf_long %>%
  filter(skin_type %in% c("LE", "NL")) %>%
  mutate(log2_conc = log2(concentration + .00001)) %>%
  group_by(study_id, visit, nmf_component) %>% 
  filter(n() == 2) %>% # Ensure both LE and NL samples exist
  summarize(
    diff_LE_NL = log2_conc[skin_type == "LE"] - log2_conc[skin_type == "NL"],
    study_period = first(period_label),
    .groups = "drop"
  ) 

create_nmf_heatmap <- function() {
  # Calculate mean log2 fold change for each cytokine and visit
  heatmap_data <- nmf_paired %>%
    group_by(nmf_component, visit) %>%
    summarize(
      mean_diff = mean(diff_LE_NL, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Create the heatmap
  ggplot(heatmap_data, aes(x = visit, y = nmf_component, fill = mean_diff)) +
    geom_tile() +
    scale_fill_gradient2(
      low = "blue", high = "red", mid = "white",
      limit = c(-2,2),
      midpoint = 0, space = "Lab",
      name = "log2(LE/NL)"
    ) +
    geom_vline(xintercept = 5.5, linetype = "dashed") +
    theme_minimal() +
    labs(
      title = "NMF Expression Differences (LE vs NL)",
      x = "Visit",
      y = "NMF"
    ) +
    theme(
      axis.text.y = element_text(size = 10),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}

plt_nmf_heatmap <- create_nmf_heatmap()

# Make the figure ----------------------------------------------------------------

lay <- rbind(
  c(1,1,1,3,3),
  c(1,1,1,3,3),
  c(2,2,2,4,4)
)


g  <- list(
  plt_cytokines,
  plt_cytokine_heatmap + 
   theme(plot.margin = margin(0,50,0,75)), 
  plt_nmf, 
  plt_nmf_heatmap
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

ggsave(filename = file.path(fig_dir, "Fig6_Final.png"),
p, width = 14, height = 12, bg = "white")


#-----------------------------------------------------------------------
# Figure 7. RNA-features tolerant to treatment with corticosteroids
#------------------------------------------------------------------------

df_rna_all <- read_delim(file.path(tab_dir, "02_SigFeatures_rna_all.csv"))
df_rna_sig <- read_delim(file.path(tab_dir, "02_SigFeatures_rna.csv"))

gene_info <- read_delim(file_paths[["gene_list"]])

# I would like to identify genes which are significant across the entire flare
# and entire treatment period (suggesting that they don't respond to treatment)

potential_unresponsive <- df_rna_sig %>% 
  group_by(feature) %>% 
  tally() %>%  
  filter(n==6) %>% pull(feature)

library(broom)

unresponsive <- df_rna_sig %>% 
  filter(feature %in% potential_unresponsive) %>% 
  mutate(visit = as.numeric(visit)) %>% 
  filter(visit>=5) %>%
  group_by(feature) %>% 
  nest() %>% 
  mutate(
    model = map(data, ~ lm(log2FoldChange ~ visit, data = .x)),  # Fit model
    tidied = map(model, tidy)  # Extract coefficients
  ) %>%
  select(feature, tidied) %>%
  unnest(tidied) %>% 
  filter(p.value > 0.1 & term == "visit") %>% 
  left_join(gene_info , by = c("feature" = "ensembl_gene_id"))

# Plot of Unresponsive RNA features ------------------------------------

plt_unresponsive <-
df_rna_all %>%
  left_join(gene_info, by = c("feature" = "ensembl_gene_id")) %>%
  mutate(
    # Create gene groups for faceting with more specific categories
    gene_group = case_when(
      # Keep original categories
      grepl("^KRT[0-9]+", external_gene_name) ~ "Keratins",
      grepl("LCE", external_gene_name) ~ "Late Cornified Envelope",
      grepl("^S100", external_gene_name) ~ "S100 Proteins",  
      grepl("^DEF", external_gene_name) ~ "Defensins",
      
      # Skin barrier related genes
      external_gene_name %in% c(
        "SPRR2A", "SPRR2B", "SPRR2G", "SPINK1", "HRNR",
        "AQP5", "PI3", "SERPINB3", "SERPINB4"
      ) ~ "Other Skin Barrier Genes",
      
      # Inflammation related genes
      external_gene_name %in% c(
        "OASL", "IFI6", "IL36A", "CD1B", "WNT5A", 
        "CRABP1", "LGALS9B"
      ) ~ "Other Inflammation Genes",
      
      # Remaining genes go into Other category
      TRUE ~ "Other"
    ),
    # Flag unresponsive genes
    unresponsive = feature %in% unresponsive$feature,
    # Create a variable for x-position of labels (only for the last point)
    is_last_point = as.numeric(visit) == 10
  ) %>%
  # Filter to only include unresponsive genes or genes in specific groups
  filter(unresponsive == TRUE | gene_group != "Other") %>%
  # Create the plot
  ggplot(aes(
    x = as.numeric(visit), 
    y = log2FoldChange, 
    group = feature,
    # Use different line styles and colors based on responsiveness
    color = unresponsive,
    alpha = unresponsive,
    linewidth = unresponsive,
    linetype = unresponsive
  )) +
  # Facets are now handled at the end of the code with ordering
  # (This line is no longer needed as we'll add an improved facet_wrap at the end)
  
  # Add lines for all genes
  geom_line() +
  # Add labels only for unresponsive genes and only at the last point
  geom_text_repel(
    data = . %>% filter(unresponsive == TRUE & is_last_point),
    aes(label = external_gene_name),
    size = 4,
    hjust = 0,
    nudge_x =3,
    direction = "y",
    segment.size = 0.2,
    segment.color = "grey50",
    box.padding = 0.3,
    point.padding = 0.5,
    max.overlaps = 20
  ) +
  # Add vertical line to separate flare and treatment periods
  geom_vline(xintercept = 5.5, linetype = "dashed", color = "gray60") +
  # Add line to show L2FC cutoffs
  geom_hline(yintercept = c(-1.5,1.5), linetype = "dashed")+
  geom_hline(yintercept = 0, linetype = "solid")+

  # Customize scales
  scale_color_manual(
    values = c("FALSE" = "gray70", "TRUE" = "#d01816"),
    name = "Unresponsive to\nTreatment"
  ) +
  scale_alpha_manual(
    values = c("FALSE" = 0.3, "TRUE" = 0.9),
    guide = "none"
  ) +
  scale_linewidth_manual(
    values = c("FALSE" = 0.5, "TRUE" = 1),
    guide = "none"
  ) +
  scale_linetype_manual(
    values = c("FALSE" = "solid", "TRUE" = "solid"),
    guide = "none"
  ) +
  # Axes labels and title
  labs(
    x = "Visit",
    y = "Log2 Fold Change (LE vs NL)",
    title = "Gene Expression Patterns Unresponsive to Corticosteroid Treatment",
    subtitle = "Highlighted genes show persistent differential expression throughout both flare and treatment periods",
    caption = "Genes are categorized by function. Red lines indicate genes that maintain differential expression despite treatment."
  ) +
  # Add annotations for flare and treatment periods
  annotate("text", x = 3, y = Inf, label = "Flare", vjust = -0.5, hjust = 0.5, size = 3.5) +
  annotate("text", x = 8, y = Inf, label = "Treatment", vjust = -0.5, hjust = 0.5, size = 3.5) +
  # Theme customization
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = "gray80", size = 0.5),
    legend.position = "bottom",
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(size = 12, face = "bold"),
    plot.subtitle = element_text(size = 10, color = "gray30"),
    axis.title = element_text(size = 10),
    legend.title = element_text(size = 9),
    # Make facet wrapping adjust for more groups
    panel.spacing = unit(1, "lines")
  ) + 
  # Add a factor ordering to control the display order of facets
  scale_x_continuous(breaks = c(1, 3, 5, 6, 8, 10)) +
  facet_wrap(~ factor(gene_group, levels = c(
    "Keratins", 
    "Late Cornified Envelope", 
    "S100 Proteins", 
    "Defensins",
    "Other Skin Barrier Genes",
    "Other Inflammation Genes",
    "Other"
  )), ncol = 3)

# Note: This code requires the 'ggrepel' package for non-overlapping labels
# If not already loaded, add: library(ggrepel)


ggsave(file.path(fig_dir, "plt_unresponsive.png"), plt_unresponsive, width = 12, height = 12, units = "in", bg = "white")