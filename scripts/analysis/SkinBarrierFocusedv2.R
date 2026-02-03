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

ce_keratin_genes <- c(
  # Cornified envelope proteins
  "LORICRIN", "LOR", "IVL", "SPRR1A", "SPRR1B", "SPRR2A", "SPRR2B", "SPRR2C", "SPRR2D", "SPRR2E", "SPRR2F", "SPRR3", "SPRR4",
  "LCE1A", "LCE1B", "LCE1C", "LCE1D", "LCE1E", "LCE2A", "LCE2B", "LCE2C", "LCE2D", "LCE2E",
  "LCE3A", "LCE3B", "LCE3C", "LCE3D", "LCE3E", "LCE4A", "LCE5A",
  "EVPL", "PPL", "CNFN", "RPTN", "HRNR",
  # S100 proteins
  "S100A7", "S100A8", "S100A9", "S100A10", "S100A11", "S100A12",
  # Keratins
  "KRT1", "KRT5", "KRT10", "KRT14",
  # Desmosomal/cornified envelope
  "CSTA", "DSG1", "DSG3", "DSC1", "CASP14", "PERP", "TGM1", "TGM3", "TGM5",
  # Envoplakin, Periplakin
  "ENV", "PERI"
)

# Define cornified envelope protein genes
tight_junction_genes <- c(
  "CLDN1", "CLDN4", "CLDN7", "OCLN", "TJP1", "TJP2", "TJP3",
  "JAM1", "JAM2", "JAM3", "CGN", "MARVELD2", "PARD3", "PARD6A", "MPDZ", "ACTN4",
  "GJA1", "GJB2", "GJB1", "GJA5", "LAMB3", "LAMC2", "LAMA3", "TJAP1"
)

lipid_barrier_genes <- c(
  "FLG", "FLG2",
  "CERS3", "ELOVL1", "ELOVL4", "ELOVL5", "ELOVL6",
  "SLC27A4", "ABCA12", "AQP3"
)

# Combine all genes and map to group
all_genes <- unique(c(ce_keratin_genes, tight_junction_genes, lipid_barrier_genes))
gene_group <- rep("skin barrier", length(ce_keratin_genes))
gene_group <- c(gene_group, rep("cornified envelope", length(tight_junction_genes)), rep("tight junction", length(lipid_barrier_genes)))
gene_group_map <- tibble(gene=unique(c(ce_keratin_genes, tight_junction_genes, lipid_barrier_genes)),
                         group=NA)
gene_group_map$group[gene_group_map$gene %in% ce_keratin_genes] <- "Cornified Envelope/Keratinization"
gene_group_map$group[gene_group_map$gene %in% tight_junction_genes] <- "Tight junctions"
gene_group_map$group[gene_group_map$gene %in% lipid_barrier_genes] <- "Lipid Barrier"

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
      id_cols = "feature") %>% 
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
                 levels = c("Lipid Barrier", "Cornified Envelope/Keratinization", "Tight junctions")),
  "Flare Group" = gsub("Flare_", "", rna_interesting_ordered$flare_group), 
  "Treat Group" = gsub("Treat_", "", rna_interesting_ordered$treat_group),
  col = list("Group" = c(
    "Lipid Barrier" = "#eae566", 
    "Cornified Envelope/Keratinization" = "#d35466", 
    "Tight junctions" = "#76e6b8"
  )),
  show_annotation_name = TRUE, 
  annotation_name_side = "top"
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
  column_title = "Differential Gene Expression of\nSelect Skin-Barrier Genes by Study Visit",
  left_annotation = row_ha,
  #top_annotation = col_ha,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 9),
  col = col_fun,
  row_names_side = "left",
  column_names_gp = gpar(fontsize = 10),
  heatmap_legend_param = list(
    title = "Log\u2082 Fold \nChange\n(LE/NL)",
    direction = "vertical"
  )
)


png("./scratch/testVstLE_scaled.png", height = 8, width = 4, units = "in", res = 300)
draw(ht, heatmap_legend_side = "bottom")
dev.off()

#Export heatmap data
write_csv(rna_interesting_ordered, file.path(tab_dir, "rna_seq", "df_barrier_genes.csv"))

#------------------------------------
# Lipids 
#------------------------------------

lipid <- read_delim(file.path(tab_dir, "01_lipid_preprocessed.csv"))
lipid_stats <- read_delim(file.path(tab_dir, "lipid", "df_paired_visit_ttest.csv"))

# Get Lipid Class Abundance 
df_lipid_classes <- lipid %>% 
  pivot_longer(-c(feature), names_to = "sample", values_to = "pmol")  %>%
  mutate(class = str_extract(feature, "[A-z]+")) %>% 
  mutate(nmol = pmol/1000) %>%
  # Rename the classes to be more broad 
  mutate(
    class = case_when(
      class %in% c("EOH", "EOP", "EOS", "EOdS") ~ "Alphahydroxy-\nsphingosines",
      class %in% c("NH", "NP", "NS", "NdS") ~ "Nonhydroxy-\nsphingosines",
      class %in% c("AH", "AP", "AS", "AdS") ~ "Omegahydroxyl-\nsphingosines",
      class == "CE" ~ "Cholesteryl Esters",
      class == "Chol" ~ "Cholesterol",
      class == "DAG" ~ "Diacylglycerol",
      class == "TAG" ~ "Triacylglycerol",
      TRUE ~ class
    )) %>%
  group_by(sample, class) %>% 
  summarize(class_nmol = sum(nmol))
  

# Calculate relative abundance
lipid_ra <- df_lipid_classes %>%
  group_by(sample) %>%
  mutate(total_nmol = sum(class_nmol, na.rm = TRUE),
         rel_abund = (class_nmol / total_nmol) * 100) %>%
  ungroup()

write_csv(lipid_ra, file.path(tab_dir, "lipid", "df_lipid_relabund.csv"))


#Lipid summary 

lipid_comp_summarized <-  lipid_ra %>% 
    left_join(meta) %>% 
  group_by(skin_type, visit, class) %>% 
  summarize(
    mean_relabund = mean(rel_abund), 
    sd_relabund = sd(rel_abund)
  )

write_csv(lipid_comp_summarized, file.path(tab_dir, "lipid", "df_lipid_comp_summarized.csv"))

# Run ADONIS analysis twice: once with visit 01 as reference, once with visit 05
run_adonis_by_ref <- function(ref_visit) {
  lipid_ra_wide <- lipid_ra %>%
    select(sample, class, rel_abund) %>%
    pivot_wider(names_from = class, values_from = rel_abund)

  pairwise_results_by_skin <- lapply(c("LE", "NL"), function(st) {
    meta_skin <- meta %>% filter(skin_type == st & analysis == "LIPID")
    lipid_skin <- lipid_ra_wide[match(meta_skin$sample, lipid_ra_wide$sample), -1]
    visits_skin <- unique(meta_skin$visit)
    res <- lapply(visits_skin[visits_skin != ref_visit], function(v) {
      idx <- meta_skin$visit %in% c(ref_visit, v)
      lipid_sub <- lipid_skin[idx, ]
      meta_sub <- meta_skin[idx, ]
      out <- (as.data.frame(adonis2(lipid_sub ~ visit, data = meta_sub, strata = meta_sub$study_id)))
      out$visit <- v
      return(as.data.frame(out))
    })
    return(bind_rows(res))
  })

  names(pairwise_results_by_skin) <- c("LE", "NL")
  
  pairwise_results_by_skin <- bind_rows(pairwise_results_by_skin, .id = "skin_type")
  
  pairwise_results_by_skin <- pairwise_results_by_skin %>% 
    rownames_to_column("term") %>% 
    mutate(term = gsub("\\.+.*$", "", term)) %>% 
    select(skin_type, term, visit, Df, SumOfSqs, R2, F, 'Pr(>F)') %>% 
    filter(term == "Model") 
  pairwise_results_by_skin$padj = p.adjust(pairwise_results_by_skin$'Pr(>F)', method = "fdr")
  pairwise_results_by_skin$ref_visit <- ref_visit
  return(pairwise_results_by_skin)
}

results_ref01 <- run_adonis_by_ref("01")
results_ref05 <- run_adonis_by_ref("05")

# Publication-quality plot: lipid class compositional abundance
df_lipidclass_relabund <- lipid_ra %>% 
  left_join(meta, by = "sample") %>% 
  filter(skin_type %in% c("LE", "NL")) 

##FIND A WAY TO DO THIS BETTER!

df_lipidclass_relabund_annot_01 <- df_lipidclass_relabund %>% 
  group_by(skin_type, visit) %>% 
  summarize(y_pos = max(rel_abund, na.rm = TRUE) + 0.4) %>% 
  left_join(results_ref01, by = c("visit", "skin_type")) %>% 
  mutate(
    signif = case_when(
      padj < 0.001 ~ "***",
      padj < 0.01 ~ "**",
      padj < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

df_lipidclass_relabund_annot_05 <- df_lipidclass_relabund %>% 
  group_by(skin_type, visit) %>% 
  summarize(y_pos = max(rel_abund, na.rm = TRUE) + 0.4) %>% 
  left_join(results_ref05, by = c("visit", "skin_type")) %>% 
  mutate(
    signif = case_when(
      padj < 0.001 ~ "***",
      padj < 0.01 ~ "**",
      padj < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

#Plot lipid class relabund
plt_lipid_class_relabund <- 
  df_lipidclass_relabund %>%
    ggplot(aes(x = factor(visit), y = rel_abund, color = class, group = class)) + 
      geom_jitter(size = 2, alpha = 0.1, width = 0.05) +
      geom_line(alpha = 0.1, aes(group = interaction(study_id, class))) +
      geom_smooth(method = "loess", se = TRUE, alpha = 0.4) +
      scale_color_brewer(palette = "Set2") +
      geom_text(
        data = df_lipidclass_relabund_annot_01,
        aes(x = factor(visit), y = 77, label = signif),
        inherit.aes = FALSE,
        size = 6, 
        color = "red"
      ) +
      geom_text(
        data = df_lipidclass_relabund_annot_05,
        aes(x = factor(visit), y = 85, label = signif),
        inherit.aes = FALSE,
        size = 6, 
        color = "blue"
      ) +
      labs(
        x = "Visit",
        y = "Relative Lipid Abundance\n(% of total measured lipids)",
        color = "Lipid Class",
        title = "Lipid Class Abundance", 
        caption = 
          "Asterisks represent significant difference in 
          lipid composition compared to visit 1 
          (<span style='color:blue;font-size:16px'>\\*</span>) 
          or Visit 5 (<span style='color:red;font-size:16px'>\\*</span>)
          "
      ) +
      theme_classic(base_size = 9) +
      theme(
        legend.position = "bottom",
        legend.text = element_text(size = 7),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        plot.title = element_text(face = "bold"),
        plot.caption = element_markdown()
      ) +
      guides(color = guide_legend(nrow = 2)) + 
      facet_wrap(~skin_type)

# Publication-quality plot: lipid class absolute abundance - supplementary?
plt_lipid_class_totalabund <- df_lipid_classes %>% 
  left_join(meta, by = "sample") %>% 
  filter(skin_type %in% c("LE", "NL")) %>%
  ggplot(aes(x = factor(visit), y = log2(class_nmol), color = class, group = class)) + 
    geom_jitter(size = 2, alpha = 0.1, width = 0.05) +
    geom_line(alpha = 0.1, aes(group = interaction(study_id, class))) +
    geom_smooth(method = "loess", se = TRUE, alpha = 0.4) +
    scale_color_brewer(palette = "Set2") +
    labs(
      x = "Visit",
      y = "Total Abundance (log2(nmol))",
      color = "Lipid Class",
      title = "C. Lipid Class Abundance in AD Skin"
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
  summarize(y_pos = max(log2(total_lipid_conc/1000), na.rm = TRUE) + 0.4) %>%
  left_join(lipid_stats, by = "visit") %>% 
  mutate(
    signif = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      p_value < 0.1 ~ ".",
      TRUE ~ ""
    )
  )

plt_total_lipid <- plt_total_lipid_data %>%
  #Add stats from paired t-test 
  ggplot(aes(x = factor(visit), y = log2(total_lipid_conc/1000), fill = skin_type, group = interaction(study_id, skin_type))) +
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
    scale_color_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
    scale_fill_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
    #scale_fill_brewer(palette = "Set2") +
    #scale_color_brewer(palette = "Set2") +
    labs(
      x = "Visit",
      y = expression("log"[2]*"(nmol)"),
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


# Stacked Bar Plot - Mean composition 
plt_lipid_composition <- 
  df_lipidclass_relabund %>% 
    #filter(!skin_type == "SK") %>% 
    group_by(visit, skin_type, class) %>% 
    summarize(
      mean_ra = mean(rel_abund)
    ) %>% 
    ggplot(aes(x=visit, y = mean_ra, fill = class)) + 
    geom_bar(stat= "identity") +
    scale_fill_brewer(palette = "Set2") +
    facet_wrap(~ skin_type)+
    theme_classic(base_size = 9) +
    labs(
      x = "Visit",
      y = "Relative Lipid Abundance\n(% of total measured lipids)",
      color = "Lipid Class",
      title = "Mean Composition of Lipid Species"
      )+
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = 7),
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      plot.title = element_text(face = "bold"),
      plot.caption = element_markdown()
    ) +
    guides(
      fill = guide_legend(nrow = 2)
    )


#-------------------------------------------------
# NMF 
#-------------------------------------------------

nmf_figures <- read_rds(file.path(fig_dir, "nmf", "all_nmf_figures.rds"))

#-------------------------------------------------
# Fillagrin and NMF relationship
#-------------------------------------------------
flg_genes <- c("ENSG00000143631")

# Import Data
rna_preprocessed <- read_delim(file.path(tab_dir, "01_rna_preprocessed.csv"))
flare_progression <- read_delim(file.path(tab_dir, "tlss", "df_tlss_response.csv"))

#Extract fillagrin mutation status 
flg_status <- read_delim(file.path(tab_dir, "01_meta_inclusion.csv")) %>% 
  select(study_id, participant_type, diag.flg) %>% 
  mutate(
    study_id = case_when(
      participant_type == "ad" ~ study_id, 
      participant_type == "control" ~ paste0(study_id, "R")
    )
  ) %>% 
  left_join(flare_progression %>% select(study_id, flare_progression, treatment_response))

#Extract fillagrin gene expression and normalize with vst
rna_flg <- rna_preprocessed %>% column_to_rownames("gene")

rna_coldata <- rna_flg %>% 
  pivot_longer(everything(), names_to = "sample", values_to = "counts") %>% 
  select(sample) %>% 
  mutate(dummy = "dummy") %>% 
  distinct() %>% 
  column_to_rownames("sample")

# Normalize with VST 
dds <- DESeq2::DESeqDataSetFromMatrix(rna_flg[,rownames(rna_coldata)], rna_coldata, design = ~ 1)  
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
rna_vst_flg <- data.frame(assay(vsd)) %>% rownames_to_column("gene") %>% 
  filter(gene %in% flg_genes) %>% # Extract the transformed matrix
  pivot_longer(!gene, names_to = "sample", values_to = "norm_expr") %>% 
  left_join(meta, by = "sample")

#Combine nmf, flg status, flg gene expression, tlss progression results 
df_flg_nmf <- nmf %>% 
  pivot_longer(!Study_ID, names_to = "nmf_factor", values_to = "nmf_conc") %>% 
  left_join(meta %>% select(sample, study_id, visit, skin_type, study_period), by = c("Study_ID" = "sample")) %>% 
  mutate(
    study_id = gsub("TM_([0-9]{2}R*)_.*", "\\1", Study_ID)
  ) %>% 
  left_join(flg_status, by = "study_id") %>% 
  left_join(rna_vst_flg %>% select(gene, norm_expr, study_id, visit, skin_type), by = c("study_id", "visit", "skin_type"))

# PLot: FLG mutation vs gene expression 
plot_FLG_mut_vs_expr <- df_flg_nmf %>% 
  select(study_id, skin_type, visit, norm_expr, diag.flg) %>% 
  filter(!is.na(norm_expr) & skin_type %in%  c("LE", "NL")) %>%
  distinct() %>% 
  ggplot(aes(x = visit, y = norm_expr, color = factor(diag.flg))) + 
  geom_point(alpha = 0.3)+
  geom_line(aes(group = interaction(skin_type, study_id)), alpha = 0.3)+
  geom_smooth(aes(group = diag.flg), method = "loess")+
  facet_wrap(~skin_type)

# PLot: FLG mutation vs total NMF 
plot_FLG_mut_vs_totalNMF <- df_flg_nmf %>%
  select(study_id, visit, skin_type, nmf_factor, nmf_conc, diag.flg) %>% 
  pivot_wider(id_cols = c(study_id, visit, skin_type, diag.flg), names_from = nmf_factor, values_from = nmf_conc) %>%
  filter(skin_type %in%  c("LE", "NL")) %>%
  ggplot(aes(x = visit, y = log2(totalNMF_corrected), color = factor(diag.flg))) + 
  geom_point(alpha = 0.3)+
  #geom_boxplot() +
  geom_line(aes(group = interaction(skin_type, study_id)), alpha = 0.3)+
  geom_smooth(aes(group = diag.flg), method = "loess")+
  facet_wrap(~skin_type)

# Linear regression  - mutFLG vs expression 
df_lmer_flg_nmf <- df_flg_nmf %>% 
    select(study_id, skin_type, visit, norm_expr, diag.flg) %>% 
    filter(!is.na(norm_expr) & skin_type %in%  c("LE", "NL", "SK")) %>%
    distinct()

lm_flg_nmf_mut_vs_gene <- lmerTest::lmer(norm_expr ~ diag.flg * skin_type * visit + (1|study_id), data = df_lmer_flg_nmf)
summary(lm_flg_nmf_mut_vs_gene)

write_csv(broom.mixed::tidy(lm_flg_nmf_mut_vs_gene), file.path(tab_dir, "nmf", "lm_mutFLG_vs_FLGexpr.csv"))

# Linear regression  - mutFLG vs NMF 
df_FLG_mut_vs_totalNMF <- df_flg_nmf %>%
  #filter(study_period == "flare") %>% 
  select(study_id, study_period, visit, skin_type, nmf_factor, nmf_conc, diag.flg) %>% 
  pivot_wider(id_cols = c(study_id, study_period, visit, skin_type, diag.flg), names_from = nmf_factor, values_from = nmf_conc) %>%
  filter(skin_type %in%  c("LE", "NL", "SK")) 

lm_flg_nmf_mut_vs_nmf <- lmerTest::lmer(log2(totalNMF_corrected) ~ diag.flg * skin_type * study_period + (1|study_id), data = df_FLG_mut_vs_totalNMF)
summary(lm_flg_nmf_mut_vs_nmf)

write_csv(broom.mixed::tidy(lm_flg_nmf_mut_vs_nmf), file.path(tab_dir, "nmf", "lm_mutFLG_vs_NMFprotein.csv"))

# Plot: Relationship between NMF factor, filaggrin mutation status, and gene expression
plt_nmf_flg <- df_flg_nmf %>%
  filter(!is.na(norm_expr), !is.na(diag.flg)) %>%
  ggplot(aes(x = visit, y = norm_expr, shape = skin_type, 
  color = factor(diag.flg), group = interaction(visit, study_id))) +
    geom_point(alpha = 0.6, size = 2) +
    geom_line()+
    #geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "dashed", size = 0.7) +
    facet_grid(skin_type ~ nmf_factor, scales = "free") +
    #scale_color_brewer(palette = "Set1") +
    labs(
      x = "NMF Concentration",
      y = "VST Expression (Filaggrin-related Genes)",
      color = "Filaggrin Mutation Status",
      title = "Relationship between NMF, Filaggrin Mutation, and Gene Expression"
    ) +
    theme_classic(base_size = 10) +
    theme(
      legend.position = "right",
      strip.text = element_text(size = 9),
      plot.title = element_text(face = "bold")
    )


# Final Figure -------

# Plot Layout
# Plot Layout
lay <- rbind(
  c(1,1,2,2),
  c(1,1,3,3),
  c(1,1,4,4) 
)

#Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

#Convert heatmaps to grobs 
g <- list(
  grid.grabExpr(draw(ht, heatmap_legend_side = "bottom")),
  plt_lipid_class_relabund,
  plt_lipid_composition,
  nmf_figures$fig_total_nmf
)

p.final <- arrangeGrob(grobs = g, layout_matrix = lay)

p <- as_ggplot(p.final) +
  cowplot::draw_plot_label(
    label = c("A", "B", "C", "D"), 
    x = c(0, 0.5, 0.5, 0.5), 
    y = c(1, 1, 0.67, 0.32)
  )

ggsave(filename = file.path(fig_dir, "skin_barrier_figure.png"),
       p, width = 13, height = 12, bg = "white")
