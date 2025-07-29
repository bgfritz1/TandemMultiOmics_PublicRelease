#------------------------------------------------------------------------------
# Immune Landscape during flare and treatment
# Here, I want to focus on the genes, cytokines, and TCR data 
# associated with changes in the immune landscape during flare and treatment 
#
# Setup -----------------------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

# Functions 

removeRedundantGOterms <- function(df_go, similarity_threshold = 0.7, return_representatives = TRUE) {
  # Step 1: Preprocessing
  df_go$gene_names_in_pathway <- str_split(df_go$gene_names_in_pathway, ",")
  df_go <- df_go[!duplicated(df_go$gene_names_in_pathway), ]
  
  # Step 2: Vector Representation
  all_genes <- unique(unlist(df_go$gene_names_in_pathway))
  pathway_matrix <- sapply(df_go$gene_names_in_pathway, function(pathway) {
    as.integer(all_genes %in% pathway)
  })
  pathway_matrix <- t(pathway_matrix)
  
  # Step 3: Compute Similarity
  similarity_matrix <- pathway_matrix %*% t(pathway_matrix)
  row_norms <- sqrt(rowSums(pathway_matrix^2))
  similarity_matrix <- similarity_matrix / (row_norms %o% row_norms)
  
  # Step 4: Clustering
  clusters <- hclust(as.dist(1 - similarity_matrix), method = "average")
  cluster_ids <- cutree(clusters, h = 1 - similarity_threshold)
  
  # Step 5: Add cluster IDs to the dataframe
  df_go$cluster_id <- cluster_ids
  
  # Step 6: Select representative pathways from each cluster
  if (return_representatives) {
    # Function to select the most representative pathway from a cluster
    select_representative <- function(cluster_df) {
      # If there's only one pathway in the cluster, return it
      if (nrow(cluster_df) == 1) {
        return(cluster_df)
      }
      
      # For clusters with multiple pathways, select the one with:
      # 1. The lowest p-value (most significant)
      # 2. In case of ties, the one with the highest gene count
      cluster_df <- cluster_df %>%
        arrange(p_val, desc(genes_in_pathway)) %>%
        slice(1)
      
      return(cluster_df)
    }
    
    # Group by cluster_id and select representatives
    representative_pathways <- df_go %>%
      # Convert gene_names_in_pathway back to character for dplyr operations
      mutate(gene_names_in_pathway = sapply(gene_names_in_pathway, paste, collapse = ",")) %>%
      group_by(cluster_id) %>%
      group_modify(~ select_representative(.x)) %>%
      ungroup()
    
    return(representative_pathways)
  }
  
  # If not returning representatives, convert gene lists back to character strings
  df_go$gene_names_in_pathway <- sapply(df_go$gene_names_in_pathway, paste, collapse = ",")
  return(df_go)
}

#------------------------------------------------------------------------------

# Read in the data

rna_de_all <- read_delim(file.path(tab_dir, "rna_seq", "DESeq_LEvsNL_all.csv"))
go_results <- read_delim(file.path(tab_dir, "rna_seq", "enrichment_results.csv"))
df_longit_groups <- read_delim(file.path(tab_dir, "rna_seq", "df_longit_features.csv"))
inflammatory_genes <- read_delim("scratch/ADinflammatorygenes.txt")
gene_ids <- read_delim("data/20240522_AllGenes.csv")
rna <- read_delim(file.path(tab_dir, "01_rna_counts.csv"))
rna_vst <- read_delim(file.path(tab_dir, "rna_seq", "rna_normalized.csv"))
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))

#---------------------------------------------------------------------

# Figure of longitudinal Patterns. 

# Prepare groupings
df_longitudinal <- 
  rna_de_all %>% 
    left_join(df_longit_groups %>% select(!contains("Visit"))) %>% 
    filter(!is.na(flare_group), !grepl("Other", flare_group)) %>% 
    select(feature, visit, flare_group, log2FoldChange) %>% 
    pivot_wider(names_from = visit, values_from = log2FoldChange) %>% 
    mutate(
      flare_group = factor(flare_group, 
        levels = unique(c(grep("Persistent", flare_group, value = T), grep("Transient", flare_group, value = T)))
      )
    )


# Extract effect type and direction
df_longitudinal <- df_longitudinal %>%
  mutate(
    effect_type = case_when(
      grepl("Persistent", flare_group) ~ "Persistent",
      grepl("Transient", flare_group) ~ "Transient",
      TRUE ~ NA_character_
    ),
    direction = case_when(
      grepl("Up", flare_group) ~ "Up",
      grepl("Down", flare_group) ~ "Down",
      TRUE ~ NA_character_
    ), 
  )

# Scale each gene (row)
df_longitudinal_scale <- df_longitudinal %>%
  rowwise() %>%
  mutate(across(starts_with("Visit_"),
                ~ (.-mean(c_across(starts_with("Visit_")), na.rm=TRUE)) / 
                  sd(c_across(starts_with("Visit_")), na.rm=TRUE))) %>%
  ungroup()

# Pivot longer for plotting
df_longitudinal_scale_long <- df_longitudinal %>%
  pivot_longer(cols = starts_with("Visit_"), names_to = "visit", values_to = "l2fc_scaled") %>% 
  # Clean up visit labels (optional: order)
  mutate(
    visit = factor(visit, levels = sort(unique(visit)))
  ) %>% filter(visit %in% c(paste0("Visit_", c("01","03","05"))))


# Plot: Up and Down in same facet, summary by specific flare_group
plt_longit <- ggplot(df_longitudinal_scale_long %>% 
mutate(flare_group = gsub("_(Up|Down)", "", flare_group)), aes(x = visit, y = l2fc_scaled, group = feature, color = flare_group)) +
  geom_line(alpha = 0.08, size = 0.5) +
  #stat_summary(aes(group = flare_group), fun = mean, geom = "line", size = 1.2, alpha = 0.9) +
  geom_smooth(aes(group = interaction(flare_group, direction)), method = "loess", se = TRUE)+
  facet_wrap(~ flare_group, ncol = 1, scales = "free_y") +
  #scale_color_brewer(palette = "Dark2") +
  labs(
    title = "Scaled longitudinal gene expression patterns by effect type",
    x = "Visit",
    y = "Scaled log2FC",
    color = "Flare group"
  ) +
  ylim(-3, 3) + 
  geom_hline(yintercept = 0, linetype = "dashed",  color = "black") +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank(),
    legend.position = "none",
    strip.background = element_rect(fill = "#f7f7f7"),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

ggsave("scratch/plt_longit_pub.png", plt_longit, width = 8, height = 5, dpi = 300)


# Heatmap of AD relevant cytokine expression: 

cyto_list <- read_delim(file.path("scratch", "ADinflammatorygenes.txt"))

df_cyto <- 
rna_de_all %>% 
  filter(feature %in% cyto_list$'ENSEMBL Gene ID') %>% 
  select(visit, feature, log2FoldChange) %>%
  pivot_wider(id_cols = feature, names_from = visit, values_from = log2FoldChange) %>% 
  left_join(gene_ids, by = c("feature" = "ensembl_gene_id")) %>% 
  left_join(df_longit_groups[,c("feature", "flare_group")], by = "feature")

cyto_hm <- as.matrix(df_cyto[,grepl("Visit", colnames(df_cyto))])
row.names(cyto_hm) <- df_cyto$external_gene_name

cyto_ha <- rowAnnotation(
  df = df_cyto %>% select(flare_group)
)

col_fun <- colorRamp2(
  c(-2,0,2),
  c("blue", "white","red")
)

ht <- Heatmap(
  cyto_hm,
  name = "Scaled_Expression",
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_title = "Genes",
  #column_title = "Visit",
  right_annotation = cyto_ha,
  #top_annotation = col_ha,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 9),
  col = col_fun,
  show_row_dend = FALSE,
  row_names_side = "left",
  column_names_gp = gpar(fontsize = 10),
  heatmap_legend_param = list(title = "L2FC", legend_height = unit(4, "cm"), direction = "horizontal")
)


# GO Enrichment Figure - Flare 

# Reduce Redundant GO terms 

go_reduced <- lapply(unique(go_results$group_name), function(x) {
  message("Reducing redundant go terms for group: ", x)
  df <- go_results %>% filter(group_name == x)
  if (nrow(df) >= 2) {
    removeRedundantGOterms(df)
  } else if (nrow(df) == 1) {
    df
  } else {
    df[0, ]
  }
}) %>% bind_rows()

# Set Up the data  
go_plot_data <- go_reduced %>%
  #filter(grepl("Flare.*Up", group_name)) %>%
  filter(grepl("Flare", group_name)) %>%
  group_by(group_name) %>%
  slice_min(p_val, n = 5) %>%
  ungroup() %>% 
  mutate(
    pathway = gsub("GOBP|_", " ", pathway), 
    direction = case_when(
      grepl("Up", group_name) ~ "Up",
      grepl("Down", group_name) ~ "Down",
      TRUE ~ NA_character_) 
  ) %>% 
  #Clean up group names 
  mutate(
    group_name = gsub("^Flare_(.*?)_(Up|Down)$", "\\1", group_name)
  )

#Make the Plot 

go_plots <- lapply(c("Up", "Down"), function(x){
  plt_go <- ggplot(go_plot_data %>% filter(direction == x), aes(y = odds_ratio, x = pathway, fill = -log10(p_val))) +
  geom_point(aes(color = -log10(p_val), size = genes_of_interest_in_pathway)) +
  geom_bar(width = 0.1, stat = "identity", aes(fill = -log10(p_val)))+
  scale_x_discrete(labels = function(x) str_wrap(x, width = 30)) +
  scale_color_viridis_c(option = "plasma", direction = -1, name = "-log10(p-value)") +
  scale_fill_viridis_c(option = "plasma", direction = -1, name = "-log10(p-value)") +
  scale_size_continuous(name = "# Genes") +
  coord_flip() + 
  facet_grid(rows = vars(group_name), cols = vars(direction), scales = "free_y", switch = "y", space = "free_y") +
  labs(
    title = "Top GO Enrichment for Flare Up Groups",
    x = "Pathway",
    y = "Odds Ratio"
  ) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    axis.text.y = element_text(size = 9),
    strip.text = element_text(face = "bold", size = 13),
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(color = "#e0e0e0")
  )

  ggsave(paste0("scratch/test_goplot", x, ".png"), plt_go, bg = "white", width = 12, height = 12, units = "in", dpi = 300)

  return(plt_go)
})
  
############

ad_genes <- read_delim(file.path("scratch/ADinflammatorygenes.txt"))

go_reduced_long <- go_reduced %>% 
  mutate(gene = str_split(gene_names_in_pathway, ",")) %>% 
  unnest(gene)

# test <- ad_genes %>% 
#   left_join(go_reduced_long, by = c("Ensembl_Gene_ID" = "gene")) %>%


test <- go_reduced %>% 
  mutate(gene = str_split(gene_names_in_pathway, ",")) %>% 
  unnest(gene) %>% 
  #filter(gene %in% ad_genes$Ensembl_Gene_ID) %>% 
  select(group_name, pathway, gene) %>% 
  distinct() %>%
  left_join(rna_de_all %>% select(feature, visit, log2FoldChange), by = c("gene" = "feature")) %>% 
  pivot_wider(names_from = "visit", values_from = "log2FoldChange") %>% 
  left_join(gene_ids, by = c("gene" = "ensembl_gene_id")) %>% 
  mutate(value = 1) %>%
  pivot_wider(names_from = group_name, values_from = value, values_fill = 0)



mat_hm <- as.matrix(test[,grepl("Visit", colnames(test))])
row.names(mat_hm) <- test$external_gene_name
mat_ha <- rowAnnotation(
  df = test %>% select(starts_with("Flare"), starts_with("Treat")), 
  show_legend = FALSE)

col_fun <- colorRamp2(
  c(-4,-2,0,2,4),
  c("blue","purple", "white", "yellow", "red")
)

# Plot heatmap
ht_inf <- Heatmap(
  mat_hm,
  name = "Log2FoldChange",
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_title = "Genes",
  #column_title = "Visit",
  right_annotation = mat_ha,
  #top_annotation = col_ha,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 9),
  col = col_fun,
  show_row_dend = FALSE, 
  row_names_side = "left",
  column_names_gp = gpar(fontsize = 10),
  heatmap_legend_param = list(title = "L2FC", legend_height = unit(4, "cm"), direction = "horizontal")
)

png("./scratch/hm.png", height = 8, width = 8, units = "in", res = 300)
draw(ht_inf, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
dev.off()

### Final Figure 

# Final Figure -------

# Plot Layout
lay <- rbind(
  c(1,1,2,2,2,3,3,3), 
  c(1,1,2,2,2,3,3,3), 
  c(1,1,2,2,2,4,4,4)
)

#Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

#Convert heatmaps to grobs 
g <- list(
  plt_longit,
  go_plots[[1]], 
  go_plots[[2]], 
  grid.grabExpr(draw(ht_inf, heatmap_legend_side = "bottom", annotation_legend_side = "bottom"))
)

p.final <- arrangeGrob(grobs = g, layout_matrix = lay)

p <- as_ggplot(p.final) +
  cowplot::draw_plot_label(
    label = c("A", "B", "C", "D"), 
    x = c(0, 0, 0.72, 0.72), 
    y = c(1, 0.70, 0.70, 0.35)
  )

ggsave(filename = file.path("scratch/test.png"),
       p, width = 12, height = 12, bg = "white")
