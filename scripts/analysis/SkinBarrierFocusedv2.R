#------------------------------------------------------------------------------
# Skin Barrier and Tight Junctions
#
# Here, I want to focus on the cytokines, genes, lipids, and nmf proteins
# associated with changes in the skin barrier during the flare and treatment
#
# Setup -----------------------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))
#------------------------------------------------------------------------------

# Import the data 
rna <- read_delim(file.path(tab_dir, "rna_seq", "rna_normalized.csv"))
rna_de_genes <- read_delim(file.path(tab_dir, "rna_seq", "DESeq_LEvsNL_sig.csv"))
rna_de_genes_all <- read_delim(file.path(tab_dir, "rna_seq", "DESeq_LEvsNL_all.csv")) 
rna_longitudinal_groups <- read_delim(file.path(tab_dir, "rna_seq", "df_longit_features.csv"))
lipid <- read_delim(file.path(tab_dir, "01_lipid_preprocessed.csv"))
nmf <- read_delim(file.path(tab_dir, "01_nmf_preprocessed.csv"))
cyto <- read_delim(file.path(tab_dir, "01_cyto_preprocessed.csv"))
gene_key <- read_delim("data/20240522_AllGenes.csv")
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))

# Reference list of skin-barrier, cornified envelope, and tight-junction genes

barrier_gene_names <- c(
  # Filaggrin and related
  "FLG", "FLG2",
  # Ceramide synthases and lipid barrier
  "CERS3", "ELOVL1", "ELOVL4", "ELOVL5", "ELOVL6",
  "SLC27A4", "ABCA12", "AQP3",
  # Cornified envelope proteins
  "LORICRIN", "IVL", "SPRR1A", "SPRR1B", "SPRR2A", "SPRR2B", "SPRR3", "SPRR4",
  "LCE1A", "LCE1B", "LCE1C", "LCE2A", "LCE2B", "LCE2C", 
  "LCE3A", "LCE3B", "LCE3C", "LCE3D", "LCE3E",
  "EVPL", "PPL", "CNFN", "RPTN", "HRNR",
  # S100 proteins
  "S100A7", "S100A8", "S100A9",
  # Keratins
  "KRT1", "KRT5", "KRT10", "KRT14",
  # Cystatin, desmogleins, desmocollins
  "CSTA", "DSG1", "DSG3", "DSC1",
  # Caspase
  "CASP14",
  # Claudins and tight junction overlap
  "CLDN1", "CLDN4", "CLDN7",
  # Tight junction proteins
  "TJP1", "TJP2", "TJP3",
  # Envoplakin, Periplakin
  "ENV", "PERI",
  # Transglutaminases
  "TGM1", "TGM3", "TGM5",
  # PERP
  "PERP"
)

# Define cornified envelope protein genes
ce_gene_names <- c(
  "LOR", "IVL", 
"SPRR1A","SPRR1B","SPRR2A","SPRR2B","SPRR2C","SPRR2D","SPRR2E","SPRR2F","SPRR3",
"LCE1A","LCE1B","LCE1C","LCE1D","LCE1E","LCE2A","LCE2B","LCE2C",
"LCE2D","LCE2E","LCE3A","LCE3B","LCE3C","LCE3D","LCE3E","LCE4A",
"LCE5A",

"EVPL", "PPL", "TGM1", "TGM3", "TGM5", "CNFN", "S100A7", "S100A8", "S100A9", 
  "S100A7",
"S100A8",
"S100A9",
"S100A10",
"S100A11",
"S100A12","RPTN", "FLG", "FLG2",
  "HRNR", "CSTA", "DSG1", "DSG3", "DSC1", "CASP14", 
"RPTN",
"CNFN"
)

tight_junction_genes <- c(
  "CLDN1", "CLDN4", "CLDN7", "OCLN", "TJP1", "TJP2", "TJP3",
  "JAM1", "JAM2", "JAM3", "CGN", "MARVELD2", "PARD3", "PARD6A", "MPDZ", "ACTN4",
  "GJA1", "GJB2", "GJB1", "GJA5", "LAMB3", "LAMC2", "LAMA3", "TJAP1"
)

# Combine all genes and map to group
all_genes <- unique(c(barrier_gene_names, ce_gene_names, tight_junction_genes))
gene_group <- rep("skin barrier", length(barrier_gene_names))
gene_group <- c(gene_group, rep("cornified envelope", length(ce_gene_names)), rep("tight junction", length(tight_junction_genes)))
gene_group_map <- tibble(gene=unique(c(barrier_gene_names, ce_gene_names, tight_junction_genes)),
                         group=NA)
gene_group_map$group[gene_group_map$gene %in% barrier_gene_names] <- "skin barrier"
gene_group_map$group[gene_group_map$gene %in% ce_gene_names] <- "cornified envelope"
gene_group_map$group[gene_group_map$gene %in% tight_junction_genes] <- "tight junction"

# Add ensembl_gene_ids 
gene_group_map <- gene_group_map %>% 
  left_join(gene_key, by = c("gene" = "external_gene_name")) %>% 
  rename(gene_symbol = gene)

# Pull out the expression of the genes of interest 

#If you want to use normalized expression - REMEMBER TO ADJUST SCALING
# rna_interesting <- rna %>%
# filter(gene %in% gene_group_map$ensembl_gene_id) %>%
# pivot_longer(-gene, names_to = "sample", values_to = "norm_expr") %>%
# left_join(meta, by = "sample") %>%
# dplyr::select(sample, study_id, visit, skin_type, gene, norm_expr) %>%
# group_by(gene, visit, skin_type) %>%
# summarize(
  # mean_norm_expr = mean(norm_expr)
# ) %>%
# pivot_wider(names_from = visit, values_from = mean_norm_expr, names_prefix = "Visit_") %>%
# left_join(gene_group_map, by = c("gene" = "ensembl_gene_id")) %>%
# arrange(group) %>%
# filter(skin_type == "LE")

# If you want to use log2foldchange  - REMEMBER TO ADJUST SCALING
rna_interesting <- 
  rna_de_genes_all %>% 
    pivot_wider(
      names_from = "visit", values_from = log2FoldChange, 
      names_prefix = "Visit_", id_cols = "feature") %>% 
    filter(feature %in% gene_group_map$ensembl_gene_id) %>%
    left_join(gene_group_map, by = c("feature" = "ensembl_gene_id")) %>%
    arrange(group) %>% 
    rename(gene = feature)

# Cluster groups to order the final matrix 

rna_interesting_ordered <- rna_interesting %>% 
  group_by(group) %>% 
  nest() %>% 
  mutate(
    scaled_data = map(data, ~.x %>% 
    dplyr::select(starts_with("Visit_")) %>%
    as.matrix() %>% 
    t() %>% scale() %>% t()), 
    gene_symbol = map2(data, scaled_data, ~ .x$gene_symbol[hclust(dist(.y))$order])
  ) %>%
  unnest(gene_symbol) %>% 
  ungroup() %>%
  dplyr::select(gene_symbol) %>% 
  left_join(rna_interesting, by = "gene_symbol") %>%  
  left_join(rna_longitudinal_groups %>% 
              select(feature, flare_group, treat_group), 
            by = c("gene" = "feature")) %>% 
  column_to_rownames("gene_symbol")

# Make matrix for heatmap 
rna_mat <- as.matrix(rna_interesting_ordered[,grepl("Visit", colnames(rna_interesting_ordered))]) #%>% 
  #t() %>% scale() %>% t() 

# Prepare row annotation for gene group
row_ha <- rowAnnotation(
  Group = factor(rna_interesting_ordered$group, 
                 levels = c("skin barrier", "cornified envelope", "tight junction")),
  Flare_group = rna_interesting_ordered$flare_group, 
  treat_group = rna_interesting_ordered$treat_group,
  col = list(Group = c(
    "skin barrier" = "#1f77b4", 
    "cornified envelope" = "#ff7f0e", 
    "tight junction" = "#2ca02c"
  )),
  show_annotation_name = TRUE
)

# Prepare column annotation for visits (optional, if you want to highlight visits)
col_ha <- HeatmapAnnotation(
  Visit = ifelse(grepl("Visit_0[1-5]", colnames(rna_mat)), "Flare", "Treatment"),
  col = list(Phase = c("Flare" = "#d62728", "Treatment" = "#2ca02c")),
  show_annotation_name = TRUE
)

col_fun <- colorRamp2(
  c(-4,-2,0,2,4),
  c("blue","purple", "white", "yellow", "red")
)

# Plot heatmap
ht <- Heatmap(
  rna_mat,
  name = "Scaled Expression",
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_title = "Genes",
  #column_title = "Visit",
  right_annotation = row_ha,
  top_annotation = col_ha,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 9),
  col = col_fun,
  row_names_side = "left",
  column_names_gp = gpar(fontsize = 10),
  heatmap_legend_param = list(title = "L2FC", legend_height = unit(4, "cm"), direction = "horizontal")
)

png("./scratch/testVstLE_scaled.png", height = 8, width = 4, units = "in", res = 300)
draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
dev.off()
 
#------------------------------------
# Lipids 
#------------------------------------

lipid <- read_delim(file.path(tab_dir, "01_lipid_preprocessed.csv"))
lipid_stats <- read_delim(file.path(tab_dir, "lipid", "df_paired_visit_ttest.csv"))

# Get Lipid Class Abundance 
df_lipid_classes <- lipid %>% 
  pivot_longer(-c(feature), names_to = "sample", values_to = "pmol")  %>%
  mutate(class = str_extract(feature, "[A-z]+")) %>% 
  # Rename the classes to be more broad 
  mutate(
    class = case_when(
      class %in% c("EOH", "EOP", "EOS", "EOdS") ~ "Ceramides (α-OH)",
      class %in% c("NH", "NP", "NS", "NdS") ~ "Cramides (Non-OH)",
      class %in% c("AH", "AP", "AS", "AdS") ~ "Ceramides (Esterified)",
      class == "CE" ~ "Cholesteryl Esters",
      class == "Chol" ~ "Cholesterol",
      class == "DAG" ~ "Diacylglycerol",
      class == "TAG" ~ "Triacylglycerol",
      TRUE ~ class
    )) %>%
  group_by(sample, class) %>% 
  summarize(class_pmol = sum(pmol))
  

# Calculate relative abundance
lipid_ra <- df_lipid_classes %>%
  group_by(sample) %>%
  mutate(total_pmol = sum(class_pmol, na.rm = TRUE),
         rel_abund = (class_pmol / total_pmol) * 100) %>%
  ungroup()

# Statistical Model model of lipid groups 

# Publication-quality plot: lipid class compositional abundance
plt_lipid_class_relabund <- lipid_ra %>% 
  left_join(meta, by = "sample") %>% 
  filter(skin_type %in% c("LE", "NL")) %>%
  ggplot(aes(x = factor(visit), y = rel_abund, color = class, group = class)) + 
    geom_jitter(size = 2, alpha = 0.1, width = 0.05) +
    geom_line(alpha = 0.1, aes(group = interaction(study_id, class))) +
    geom_smooth(method = "loess", se = TRUE, alpha = 0.4) +
    scale_color_brewer(palette = "Set2") +
    labs(
      x = "Visit",
      y = "Compositional Abundance (%)",
      color = "Lipid Class",
      title = "C. Longitudinal Lipid Class Abundance in Lesional Skin"
    ) +
    theme_classic(base_size = 9) +
    theme(
      legend.position = "right",
      legend.text = element_text(size = 7),
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      plot.title = element_text(face = "bold")
    ) +
    guides(color = guide_legend(ncol = 1)) + 
    facet_wrap(~skin_type)

# Publication-quality plot: lipid class absolute abundance - supplementary?
plt_lipid_class_totalabund <- df_lipid_classes %>% 
  left_join(meta, by = "sample") %>% 
  filter(skin_type %in% c("LE", "NL")) %>%
  ggplot(aes(x = factor(visit), y = log2(class_pmol), color = class, group = class)) + 
    geom_jitter(size = 2, alpha = 0.1, width = 0.05) +
    geom_line(alpha = 0.1, aes(group = interaction(study_id, class))) +
    geom_smooth(method = "loess", se = TRUE, alpha = 0.4) +
    scale_color_brewer(palette = "Set2") +
    labs(
      x = "Visit",
      y = "Total Abundance (log2(pmol))",
      color = "Lipid Class",
      title = "C. Longitudinal Lipid Class Abundance in Lesional Skin"
    ) +
    theme_classic(base_size = 9) +
    theme(
      legend.position = "right",
      legend.text = element_text(size = 7),
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      plot.title = element_text(face = "bold")
    ) +
    guides(color = guide_legend(ncol = 1)) + 
    facet_wrap(~skin_type)


# Plot total lipid concentration -----------------

# Make data set with stats results
plt_total_lipid_data <- lipid %>% 
  pivot_longer(-feature, names_to = "sample", values_to = "conc") %>% 
  group_by(sample) %>% 
  summarize(
    total_lipid_conc = sum(conc)
  ) %>% 
  left_join(meta, by = "sample") %>% 
  mutate(skin_type = factor(skin_type, levels = c("SK", "NL", "LE")))

annotation_df <- plt_total_lipid_data %>%
  group_by(visit) %>%
  summarize(y_pos = max(log2(total_lipid_conc), na.rm = TRUE) + 0.4) %>%
  left_join(lipid_stats, by = "visit") %>% 
  mutate(
    signif = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

plt_total_lipid <- plt_total_lipid_data %>%
  #Add stats from paired t-test 
  ggplot(aes(x = factor(visit), y = log2(total_lipid_conc), fill = skin_type, group = interaction(study_id, skin_type))) +
    geom_point(aes(color = skin_type), position = position_dodge(width = 0.5), size = 2, alpha = 0.3) +
    geom_line(aes(color = skin_type), position = position_dodge(width = 0.5), alpha = 0.1) +
    #geom_boxplot(aes(group = interaction(visit, skin_type)), position = position_dodge(width = 0.7), alpha = 0.5, outlier.shape = NA) +
    geom_smooth(aes(color = skin_type, group = skin_type), level = 0.99) + 
    geom_text(
      data = annotation_df,
      aes(x = factor(visit), y = y_pos, label = signif),
      inherit.aes = FALSE,
      size = 7
    ) +
    scale_fill_brewer(palette = "Set2") +
    scale_color_brewer(palette = "Set2") +
    labs(
      x = "Visit",
      y = expression("Total Lipid Concentration (log"[2]*"(pmol))"),
      fill = "Skin Type",
      color = "Skin Type",
      title = "Total Lipid Concentration by Visit and Skin Type", 
      caption = "Asterisk represents p-value less than 0.001 (***), 0.01 (**), 0.05 (*) based paired t-test between LE and NL")+
    theme_classic(base_size = 9) +
    theme(
      legend.position = "right",
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      plot.title = element_text(face = "bold")
)


#-------------------------------------------------
# NMF 
#-------------------------------------------------

nmf_figures <- read_rds(file.path(fig_dir, "nmf", "all_nmf_figures.rds"))


# Final Figure -------

# Plot Layout
lay <- rbind(
  c(1,1,2,2),
  c(1,1,3,3),
  c(1,1,4,4), 
  c(1,1,4,4)
)

#Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

#Convert heatmaps to grobs 
g <- list(
  grid.grabExpr(draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")),
  plt_total_lipid,
  plt_lipid_class_relabund,
  nmf_figures$fig_profiles
)

p.final <- arrangeGrob(grobs = g, layout_matrix = lay)

p <- as_ggplot(p.final) +
  cowplot::draw_plot_label(
    label = c("A", "B", "C", "D"), 
    x = c(0, 0, 0.72, 0.72), 
    y = c(1, 0.70, 0.70, 0.35)
  )

ggsave(filename = file.path(fig_dir, "skin_barrier_figure.png"),
       p, width = 13, height = 12, bg = "white")
