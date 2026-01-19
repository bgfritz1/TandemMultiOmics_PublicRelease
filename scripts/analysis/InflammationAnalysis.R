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

# Reduce Redundant GO Terms 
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

#---------------------------------------------------------------------

# Figure of longitudinal Patterns 


# Function to plot longitudinal patterns for a given group and visits
plot_longitudinal_patterns <- function(df_de, df_groups, group_type = c("flare", "treatment"), visit_nums = c("01", "03", "05"), output_path = NULL) {
  
  if(group_type == "flare"){
    df_groups <- df_groups %>% 
      mutate(term_group = flare_group)
    
    group_levels = unique(c(grep("Persistent", df_groups$flare_group, value = TRUE), grep("Transient", df_groups$flare_group, value = TRUE)))

  } else if(group_type == "treatment"){
    df_groups <- df_groups %>% 
      mutate(term_group = treat_group)

    group_levels <- unique(
      c(grep("Surpressed", df_groups$term_group, value = TRUE), 
      grep("Activated", df_groups$term_group, value = TRUE), 
      grep("Unaffected", df_groups$term_group, value = TRUE), 
      grep("Recurring", df_groups$term_group, value = TRUE), 
      grep("Other", df_groups$term_group, value = TRUE)))
    
  }

  # Prepare groupings
  df_longitudinal <- 
    df_de %>% 
      left_join(df_groups %>% select(!contains("Visit"))) %>% 
      filter(!is.na(term_group), !grepl("Other", term_group)) %>% 
      select(feature, visit, term_group, log2FoldChange) %>% 
      pivot_wider(names_from = visit, values_from = log2FoldChange) %>% 
      mutate(
        term_group = factor(term_group, 
          levels = group_levels)
        )

  # Extract effect type and direction
  df_longitudinal <- df_longitudinal %>%
    mutate(
      direction = case_when(
        grepl("Up", term_group) ~ "Up",
        grepl("Down", term_group) ~ "Down",
        TRUE ~ NA_character_
      )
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
    mutate(
      visit = factor(visit, levels = sort(unique(visit)))
    ) %>% filter(visit %in% paste0("Visit_", visit_nums))

  # Plot: Up and Down in same facet, summary by specific term_group
  plt_longit <- ggplot(df_longitudinal_scale_long %>% 
    mutate(term_group = gsub("_(Up|Down)", "", term_group)), aes(x = visit, y = l2fc_scaled, group = feature, color = term_group)) +
    geom_line(alpha = 0.08, size = 0.5) +
    geom_smooth(aes(group = interaction(term_group, direction)), method = "loess", se = TRUE) +
    facet_wrap(~ term_group, ncol = 1, scales = "free_y") +
    labs(
      title = paste("Longituindal \nExpression \nPatterns (", group_type, ")"),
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


  cyto_list <- read_delim(file.path("scratch", "ADinflammatorygenes.txt"))

  df_cyto <- 
    df_de %>% 
      filter(feature %in% cyto_list$'Ensembl_Gene_ID') %>% 
      select(visit, feature, log2FoldChange) %>%
      pivot_wider(id_cols = feature, names_from = visit, values_from = log2FoldChange) %>% 
      left_join(gene_ids, by = c("feature" = "ensembl_gene_id")) %>% 
      left_join(df_groups[,c("feature", "term_group")], by = "feature")
  
  
  cyto_hm <- as.matrix(df_cyto[,grepl("Visit", colnames(df_cyto))])
  row.names(cyto_hm) <- df_cyto$external_gene_name

  cyto_ha <- rowAnnotation(
    df = df_cyto %>% select(term_group)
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

  # Analysis of GO terms 
  # Set Up the data  
  go_group <- ifelse(group_type == "treatment", "Treat", "Flare")

  go_plot_data <- go_reduced %>%
    #filter(grepl("Flare.*Up", group_name)) %>%
    filter(grepl(go_group, group_name, ignore.case = TRUE)) %>%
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
      group_name = gsub(paste0("^",go_group,"_(.*?)_(Up|Down)$"), "\\1", group_name)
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
      title = paste0("Go Enrichment: ", group_type, "\n(",x,"-regulated)"),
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

    ggsave(paste0("scratch/test_goplot", x, "_", go_group, ".png"), plt_go, bg = "white", width = 12, height = 12, units = "in", dpi = 300)

    return(plt_go)
  })

  # Save plot if output_path is provided
  if (!is.null(output_path)) {
    ggsave(output_path, plt_longit, width = 8, height = 5, dpi = 300)
  }
  
  #Output plot list 
  out <- list(
    "longit_patterns" = plt_longit, 
    "cyto_plot" = ht, 
    "go_plots" = go_plots
  )

  return(out)
}

res <- list(
# Plot for flare group (visits 1,3,5)
plt_go_flare = plot_longitudinal_patterns(rna_de_all, df_longit_groups, group_type = "flare", visit_nums = c("01", "03", "05"), output_path = "scratch/plt_longit_flare.png"), 

# Plot for treatment group (visits 6,8,10)
plt_go_treatment = plot_longitudinal_patterns(rna_de_all, df_longit_groups, group_type = "treatment", visit_nums = c("06", "08", "10"), output_path = "scratch/plt_longit_treatment.png")
)


#----------------------
# Plot Final Figures
#----------------------


lapply(seq_along(res), function(x){

go_res <- res[[x]]

# Plot Layout
lay <- rbind(
  c(1,1,2,2,2,3,3,3), 
  c(1,1,2,2,2,3,3,3), 
  c(1,1,2,2,2,3,3,3), 
  c(1,1,2,2,2,4,4,4)
)

#Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

#Convert heatmaps to grobs 
g <- list(
  go_res$longit_patterns,
  go_res$go_plots[[1]], 
  go_res$go_plots[[2]], 
  grid::rectGrob(gp = grid::gpar(col = NA)) # empty space instead of plot 4
)

p.final <- arrangeGrob(grobs = g, layout_matrix = lay)

p <- as_ggplot(p.final) +
  cowplot::draw_plot_label(
    label = c("A", "B", "C"), 
    x = c(0, 0.3, 0.63), 
    y = c(1, 1, 1)
  )

ggsave(filename = file.path("scratch/", paste0(names(res)[x], "fig.png")),
       p, width = 12, height = 12, bg = "white")

})

# Analyze Longituindal Groups During Treatment 

df_longit_groups %>%
  filter(grepl("Surpressed", treat_group)) %>%
  left_join(gene_ids, by = c("feature" = "ensembl_gene_id")) %>%
  select(feature, flare_group, treat_group, external_gene_name) %>%
  left_join(rna_de_all, by = "feature") %>%
  filter(baseMean>10) %>%
  pivot_wider(id_cols = c(feature, external_gene_name, treat_group), names_from = visit, values_from = log2FoldChange) %>%
  filter(external_gene_name %in% inflammatory_genes$Gene)

test2 <- 
df_longit_groups %>%
  filter(grepl("Surpressed.*Down", treat_group)) %>%
  left_join(gene_ids, by = c("feature" = "ensembl_gene_id")) %>%
  select(feature, flare_group, treat_group, external_gene_name) %>%
  left_join(rna_de_all, by = "feature") %>%
  filter(baseMean>10) %>%
  pivot_wider(id_cols = c(feature, external_gene_name, treat_group), names_from = visit, values_from = log2FoldChange) %>% 
  mutate(
    mean_l2fc = rowMeans(select(., Visit_01, Visit_03, Visit_05), na.rm = TRUE) -
                rowMeans(select(., Visit_06, Visit_08, Visit_10), na.rm = TRUE)
  ) %>% 
  group_by(treat_group) %>% 
  arrange(desc(mean_l2fc))

write_csv(test2, "scratch/surpressed_genes.csv")


test3 <- 
df_longit_groups %>%
 # filter(grepl("Other", treat_group)) %>%
  left_join(gene_ids, by = c("feature" = "ensembl_gene_id")) %>%
  select(feature, flare_group, treat_group, external_gene_name) %>%
  left_join(rna_de_all, by = "feature") %>%
  filter(baseMean>10) %>%
  pivot_wider(id_cols = c(feature, external_gene_name, treat_group), names_from = visit, values_from = log2FoldChange) %>% 
  mutate(
    mean_l2fc = rowMeans(select(., Visit_01, Visit_03, Visit_05), na.rm = TRUE) -
                rowMeans(select(., Visit_06, Visit_08, Visit_10), na.rm = TRUE)
  ) %>% 
  group_by(treat_group) %>% 
  arrange(desc(mean_l2fc))

# New Main RNA Figure 

# Heatmap of Relevant Inflammatory Genes 

interesting_genes <- list(
  th2_inflammation         = c("IL1RL1", "IL4", "IL5", "IL13", "IL31", "IL33", "TSLP", "CCL17", "CCL22", "STAT6", "PTGDR2"),
  th22_cytokines           = c("IL22"),
  th1_cytokines            = c("IFNG"),
  th17_cytokines           = c("IL17B", "IL17D", "IL17RB", "IL17RD"),
  chemokines               = c("CXCL9", "CXCL10", "CXCL11"),
  transcription_factors    = c("STAT1", "STAT3", "STAT5A", "STAT5B", "GATA3", "TBX21", "RORC", "AHR", "IRF4", "KLF4", "OVOL1", "ZNF750", "TP63", "NFKB1", "RELA"),
  basal_keratins           = c("KRT5", "KRT14"),
  differentiation_keratins = c("KRT1", "KRT10", "KRT2"),
  hyperproliferative_keratins = c("KRT6A", "KRT6B", "KRT6C", "KRT16", "KRT17"),
  metalloproteases         = c("ADAM8", "MMP1", "MMP2", "MMP3", "MMP9", "MMP12"),
  antimicrobial_peptides   = c("DEFB4A", "DEFB4B", "CAMP"),
  s100_alarmins            = c("S100A7", "S100A8", "S100A9")
) 

# Convert into data frame
gene_df <- interesting_genes %>%
  lapply(function(x) tibble(gene = x)) %>%
  bind_rows(.id = "group") %>% 
  left_join(gene_ids, by = c("gene" = "external_gene_name")) %>%
  na.omit()


#Add Longituindal groups 
gene_df <- gene_df %>% 
  left_join(df_longit_groups, by = c("ensembl_gene_id" = "feature"))


# Make matrix 
df_mat <- gene_df  %>%
  #Get DE values 
  left_join(rna_de_all, by = c("ensembl_gene_id" = "feature")) %>% 
  pivot_wider(id_cols = c(gene,group, flare_group, treat_group), names_from = visit, values_from = log2FoldChange)


# Heatmap 

inf_hm <- as.matrix(df_mat[,grepl("Visit", colnames(df_mat))])
row.names(inf_hm) <- df_mat$gene

inf_ha <- rowAnnotation(
  df = df_mat %>% select(group, flare_group, treat_group)
)

col_fun <- colorRamp2(
  c(-4,-2,0,2,4),
  c("blue","purple", "white", "orange", "red")
)

ht <- Heatmap(
  inf_hm,
  name = "Scaled_Expression",
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_title = "Genes",
  column_title = "Log2FoldChange (LE-NL) of \nSelect Inflammatory Genes",
  right_annotation = inf_ha,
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

# Get other RNA figs 

rna_figs <- read_rds(file.path(fig_dir, "rna", "all_figs.rds"))

# Put the Figure Together -------------------------------------- 

lay <- rbind(
  c(4,4,1,1),
  c(2,3,1,1),
  c(5,6,1,1)
)

#Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

#Convert heatmaps to grobs 
g <- list(
  grid.grabExpr(draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")),
  rna_figs[["rna_venn_flare"]], 
  rna_figs[["rna_venn_treat"]], 
  rna_figs$rna_seq_figs$de_updown, 
  rna_figs$rna_seq_figs$pca_skin + theme(legend.position = "bottom") + labs(title = "PCA: \nSkin Type"),
  rna_figs$rna_seq_figs$pca_period + theme(legend.position = "bottom")  + labs(title = "PCA: \nStudy_Period")
)

p.final <- arrangeGrob(grobs = g, layout_matrix = lay)

p <- as_ggplot(p.final) +
  cowplot::draw_plot_label(
    label = c("A", "B", "C", "D"), 
    x = c(0, 0.5, 0.5, 0.5), 
    y = c(1, 1, 0.70, 0.35)
  )

ggsave(filename = file.path("scratch/", "rna_fig.png"),
       p, width = 14, height = 14, bg = "white")

#--------------------------------
# New RNA FIgure incl cytokine 
#--------------------------------

#---------------------------------
# New RNA Heatmap
#----------------------------------

test <- rna_de_all %>% 
    left_join(df_longit_groups, by = "feature") %>% 
    mutate(
      flare_group = factor(flare_group, 
        levels = c(
          "Flare_PersistentEarly_Up",
          "Flare_PersistentEarly_Down",
          "Flare_PersistentMid_Up",
          "Flare_PersistentMid_Down",
          "Flare_PersistentLate_Up",
          "Flare_PersistentLate_Down",
          "Flare_TransientEarly_Up",
          "Flare_TransientEarly_Down",
          "Flare_TransientMid_Up",
          "Flare_TransientMid_Down",
          "Flare_TransientLate_Up",
          "Flare_TransientLate_Down",
          "Flare_Other"
        )
      )
    ) %>% 
  left_join(gene_ids, by = c("feature" = "ensembl_gene_id")) %>% 
  select(external_gene_name, visit, flare_group, log2FoldChange) %>% 
  drop_na() %>% 
  pivot_wider(values_from = log2FoldChange, names_from = visit) %>% 
  group_by(flare_group, external_gene_name) %>%
  mutate(
    mean_flare_l2fc = mean(c(Visit_01, Visit_03, Visit_05))
  ) %>% 
  ungroup()

# Set total number of genes to select
total_genes <- 120

# Calculate proportional allocation with floor, and track remainders using unique genes
group_counts <- test %>%
  group_by(flare_group) %>%
  summarise(n = n_distinct(external_gene_name)) %>%
  mutate(
    prop = n / sum(n) * total_genes,
    n_select = floor(prop),
    remainder = prop - n_select
  )

# For each group, select top unique genes by mean_flare_l2fc
top_genes <- purrr::map_dfr(
  seq_len(nrow(group_counts)),
  function(i) {
    group <- group_counts$flare_group[i]
    n_select <- group_counts$n_select[i]
    print(paste0("selecting ", n_select, " genes from ", group))
    test %>%
      filter(flare_group == group) %>%
      arrange(desc(mean_flare_l2fc)) %>%
      slice_head(n = n_select)
  }
) 

# Filter out flare_groups with less than 7 genes and 'Flare_Other'
valid_groups <- top_genes %>%
  group_by(flare_group) %>%
  filter(n() >= 7) %>%
  pull(flare_group) %>%
  unique()
top_genes <- top_genes %>% 
  filter(flare_group %in% valid_groups) %>%
  filter(flare_group != "Flare_Other")

# Check the result
nrow(top_genes) # After filtering
length(unique(top_genes$external_gene_name)) # After filtering


# --- ComplexHeatmap visualization ---
library(ComplexHeatmap)
library(circlize)

# Prepare matrix for heatmap: genes as rows, visits as columns
hm_mat <- top_genes %>%
  select(external_gene_name, flare_group, contains("Visit")) %>%
  distinct() %>%
  tibble::column_to_rownames("external_gene_name") %>%
  select("Visit_01", "Visit_03", "Visit_05") %>%
  as.matrix()



# Assign a color to each flare_group
flare_groups <- unique(top_genes$flare_group)
predefined_colors <- RColorBrewer::brewer.pal(n = 12, name = "Set3") # Use "Set3" palette
flare_group_colors <- setNames(predefined_colors, flare_groups)

# Create a named list of placeholder ggplots for each group
# Import longituindal patterns 
library(ggplot2)
my_ggplots <- lapply(rna_figs$rna_longit_figs$flare[flare_groups], function(x){
  x + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  theme(
    plot.title = element_blank()
  ) +
  labs(y = "Scaled\nExpression")
})

# Prepare a vector for row splitting by flare_group
row_split <- top_genes$flare_group[match(rownames(hm_mat), top_genes$external_gene_name)]

# Color mapping for heatmap
col_fun <- circlize::colorRamp2(
  c(-4, -1, 0, 2, 4),
  c("darkblue", "blue", "white", "orange", "red")
)

# Annotation block for each flare_group, similar to example
row_anno <- rowAnnotation(
  flare_group = anno_block(
    gp = gpar(fill = flare_group_colors),
    panel_fun = function(index, levels) {
      group = levels[which(levels == row_split[index][1])]
      grid.rect(gp = gpar(fill = flare_group_colors[group], col = "black"))
      group = gsub("_", "\n", group)
      grid.text(group, 0.5, 0.5, gp = gpar(col = "black", fontsize = 10))
    },
    width = unit(2.5, "cm")
  )
)


# Create a list of grobs for each group
my_grobs <- lapply(my_ggplots, function(p) grid::grid.grabExpr(print(p)))

# Set up right annotation with one slice per group, fixed height for each ggplot
right_anno <- rowAnnotation(
  gg = anno_empty(
    border = FALSE,
    width = unit(3, "in"),
    height = unit(length(flare_groups), "cm")
  ),
  show_annotation_name = FALSE
)

ht <- Heatmap(
  hm_mat,
  name = "log2FC",
  col = col_fun,
  heatmap_legend_param = list(
    direction = "horizontal"
  ),
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 8),
  show_column_names = TRUE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  left_annotation = row_anno,
  right_annotation = right_anno,
  row_names_side = "left",
  row_split = row_split,
  row_title = "Genes",
  column_title = "Visit"
)



draw(ht, heatmap_legend_side = "right", annotation_legend_side = "bottom")

# Add ggplots to the right annotation using decorate_annotation, one per group, fixed size
for (i in seq_along(flare_groups)) {
  decorate_annotation("gg", slice = i, {
    grid.draw(my_grobs[[i]])
  })
}

# Export the heatmap as a PNG file
png("scratch/heatmap_with_ggplots.png", width = 10, height = 12, units = "in", res = 300)
draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
for (i in seq_along(flare_groups)) {
  decorate_annotation("gg", slice = i, {
    grid.draw(my_grobs[[i]])
  })
}
dev.off()

#------------------
# New RNA Figure 
#-----------------

#Cyto 
cyto_figs <- read_rds(file.path(fig_dir, "cytokines", "cyto_figs.rds"))
cyto_corr_figs <- read_rds(file.path(fig_dir, "cytokines", "cyto_corr_figs.rds"))

lay <- rbind(
  c(1,1,2,2,2,2),
  c(1,1,2,2,2,2),
  c(3,3,2,2,2,2),
  c(3,3,2,2,2,2),
  c(4,4,4,4,5,5), 
  c(4,4,4,4,5,5)
)

#Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

g <- list(
  rna_figs$rna_seq_figs$de_updown,
  #Heatmap with annotations
  grid.grabExpr({
    draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
    for (i in seq_along(flare_groups)) {
      decorate_annotation("gg", slice = i, {
        grid.draw(my_grobs[[i]])
      })
    }
  }),
  rna_figs[["rna_venn_flare"]], 
  cyto_figs[["longitudinal_profiles"]], 
  grid.grabExpr(draw(cyto_corr_figs[["LE_flare"]]))
)

p.final <- arrangeGrob(grobs = g, layout_matrix = lay)

p <- as_ggplot(p.final) +
  cowplot::draw_plot_label(
    label = c("A", "B", "C", "D", "E"),
    x = c(0, 0, 0.3, 0, 0.65), 
    y = c(1, 0.66, 1, 0.33, 0.335)
  )

ggsave(filename = file.path(fig_dir, "Fig3_final.png"),
       p, width = 14, height = 15, bg = "white")
