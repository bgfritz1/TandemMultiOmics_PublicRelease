#=====================================================================================
# FIGURE 2: Skin Barrier
#=====================================================================================
source(paste0(here::here(), "/scripts/00_config.R"))


# Figure 2A - Skin Barrier Genes Heatmap =============================================

#Import DE data - not GDPR sensitive
rna_de_genes_all <- read_delim(file.path(tab_dir, "rna_seq", "DESeq_LEvsNL_all.csv")) 
gene_key <- read_delim("data/20240522_AllGenes.csv")
rna_longitudinal_groups <- read_delim(file.path(tab_dir, "rna_seq", "df_longit_features.csv"))

# Lists of select genes 
ce_keratin_genes <- c(
  "LORICRIN", "LOR", "IVL", "SPRR1A", "SPRR1B", "SPRR2A", "SPRR2B", "SPRR2C", "SPRR2D", "SPRR2E", "SPRR2F", "SPRR3", "SPRR4",
  "LCE1A", "LCE1B", "LCE1C", "LCE1D", "LCE1E", "LCE2A", "LCE2B", "LCE2C", "LCE2D", "LCE2E",
  "LCE3A", "LCE3B", "LCE3C", "LCE3D", "LCE3E", "LCE4A", "LCE5A",
  "EVPL", "PPL", "CNFN", "RPTN", "HRNR",
  "S100A7", "S100A8", "S100A9", "S100A10", "S100A11", "S100A12",
  "KRT1", "KRT5", "KRT10", "KRT14",
  "CSTA", "DSG1", "DSG3", "DSC1", "CASP14", "PERP", "TGM1", "TGM3", "TGM5",
  "ENV", "PERI"
)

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

# Figure 2B - Total Lipid Concentration ================================================

#If using non-GDPR analysis, remove comments from below

## Import Data - GDPR sensitive ---------------------------------------------------------
#lipid <- read_delim(file.path(tab_dir, "01_lipid_preprocessed.csv"))
#meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))
#
#df_total_lipid <- lipid %>% 
#  pivot_longer(-feature, names_to = "sample", values_to = "conc") %>% 
#  group_by(sample) %>% 
#  summarize(
#    total_lipid_conc = sum(conc)
#  ) %>% 
#  left_join(meta %>% select(sample, visit, skin_type), by = "sample") %>% 
#  mutate(skin_type = factor(skin_type, levels = c("SK", "NL", "LE"))) %>% 
#  select(!sample)
#
#write_delim(df_total_lipid, file.path(tab_dir, "lipid", "Fig2B_data_noIDs.csv"))

##------------------------------------------------------------------------------------------

# Import data - nonGDPR sensitive
lipid <- read_delim(file.path(tab_dir, "lipid", "Fig2B_data_noIDs.csv"))
lipid_stats <- read_delim(file.path(tab_dir, "lipid", "df_paired_visit_ttest.csv"))

# Make annotations for plot 
annotation_df <- lipid %>%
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

# Make the plot (without personal identifiers)
plt_total_lipid <- lipid %>%
  #Add stats from paired t-test 
  ggplot(aes(x = factor(visit), y = log2(total_lipid_conc/1000), fill = skin_type, group = skin_type)) +
    geom_point(aes(color = skin_type), position = position_dodge(width = 0.5), size = 2, alpha = 0.3) +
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

# Figure 2C - Lipid Class Abundance ================================================

# Import Data and Analyuze -----GDPR Sensitive----------------------------------------

##Import 
#lipid <- read_delim(file.path(tab_dir, "01_lipid_preprocessed.csv"))
#meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))
#
## Get Lipid Class Abundance 
#df_lipid_classes <- lipid %>% 
#  pivot_longer(-c(feature), names_to = "sample", values_to = "pmol")  %>%
#  mutate(class = str_extract(feature, "[A-z]+")) %>% 
#  mutate(nmol = pmol/1000) %>%
#  # Rename the classes to be more broad 
#  mutate(
#    class = case_when(
#      class %in% c("EOH", "EOP", "EOS", "EOdS") ~ "Alphahydroxy-\nsphingosines",
#      class %in% c("NH", "NP", "NS", "NdS") ~ "Nonhydroxy-\nsphingosines",
#      class %in% c("AH", "AP", "AS", "AdS") ~ "Omegahydroxyl-\nsphingosines",
#      class == "CE" ~ "Cholesteryl Esters",
#      class == "Chol" ~ "Cholesterol",
#      class == "DAG" ~ "Diacylglycerol",
#      class == "TAG" ~ "Triacylglycerol",
#      TRUE ~ class
#    )) %>%
#  group_by(sample, class) %>% 
#  summarize(class_nmol = sum(nmol))
#  
## Calculate relative abundance
#lipid_ra <- df_lipid_classes %>%
#  group_by(sample) %>%
#  mutate(total_nmol = sum(class_nmol, na.rm = TRUE),
#         rel_abund = (class_nmol / total_nmol) * 100) %>%
#  ungroup()
#
##Add metadata for plotting 
#df_lipidclass_relabund <- lipid_ra %>% 
#  left_join(meta, by = "sample") %>% 
#  filter(skin_type %in% c("LE", "NL")) 
#
## Run ADONIS analysis twice: once with visit 01 as reference, once with visit 05
#run_adonis_by_ref <- function(ref_visit) {
#  lipid_ra_wide <- lipid_ra %>%
#    select(sample, class, rel_abund) %>%
#    pivot_wider(names_from = class, values_from = rel_abund)
#
#  pairwise_results_by_skin <- lapply(c("LE", "NL"), function(st) {
#    meta_skin <- meta %>% filter(skin_type == st & analysis == "LIPID")
#    lipid_skin <- lipid_ra_wide[match(meta_skin$sample, lipid_ra_wide$sample), -1]
#    visits_skin <- unique(meta_skin$visit)
#    res <- lapply(visits_skin[visits_skin != ref_visit], function(v) {
#      idx <- meta_skin$visit %in% c(ref_visit, v)
#      lipid_sub <- lipid_skin[idx, ]
#      meta_sub <- meta_skin[idx, ]
#      out <- (as.data.frame(adonis2(lipid_sub ~ visit, data = meta_sub, strata = meta_sub$study_id)))
#      out$visit <- v
#      return(as.data.frame(out))
#    })
#    return(bind_rows(res))
#  })
#
#  names(pairwise_results_by_skin) <- c("LE", "NL")
#  
#  pairwise_results_by_skin <- bind_rows(pairwise_results_by_skin, .id = "skin_type")
#  
#  pairwise_results_by_skin <- pairwise_results_by_skin %>% 
#    rownames_to_column("term") %>% 
#    mutate(term = gsub("\\.+.*$", "", term)) %>% 
#    select(skin_type, term, visit, Df, SumOfSqs, R2, F, 'Pr(>F)') %>% 
#    filter(term == "Model") 
#  pairwise_results_by_skin$padj = p.adjust(pairwise_results_by_skin$'Pr(>F)', method = "fdr")
#  pairwise_results_by_skin$ref_visit <- ref_visit
#  return(pairwise_results_by_skin)
#}
#
#results_ref01 <- run_adonis_by_ref("01")
#results_ref05 <- run_adonis_by_ref("05")
#
##Export Adonis results
#write_delim(results_ref01, file.path(tab_dir, "lipid", "lipid_relabund_ttest_flare_refDay1.csv"))
#write_delim(results_ref05, file.path(tab_dir, "lipid", "lipid_relabund_ttest_flare_refDay5.csv"))
#
##Export lipid relabund without IDs
#write_delim(
#  df_lipidclass_relabund %>% select(visit, skin_type, class, rel_abund), 
#  file.path(tab_dir, "lipid", "df_lipidclass_relabund_NoIDs.csv")
#)

#-----------------------------------------------------------------------------------

# Import the data without IDS
df_lipidclass_relabund <- read_delim(file.path(tab_dir, "lipid", "df_lipidclass_relabund_NoIDs.csv"))
results_ref01 <- read_delim(file.path(tab_dir, "lipid", "lipid_relabund_ttest_flare_refDay1.csv"))
results_ref05 <- read_delim(file.path(tab_dir, "lipid", "lipid_relabund_ttest_flare_refDay5.csv"))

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
      #geom_line(alpha = 0.1, aes(group = interaction(study_id, class))) +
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
        y = "Relative Lipid Abundance\n(% of total measured lipids) (%)",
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
        y = "Mean Relative Lipid Abundance\n(% of total measured lipids)",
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

# Figure 2D - NMF ===================================================

##Import data -------GDPR Sensitive!---------------------------------------
#nmf <- read_delim(file.path(tab_dir, "nmf", "nmf_preprocessed_long.csv"))
#
#nmf_long <- nmf %>%
#  dplyr::left_join(meta, by = "sample") %>%
#  dplyr::filter(skin_type %in% c("LE", "NL", "SK")) %>% 
#  dplyr::mutate(
#    visit = factor(visit, levels = c("01", "02", "03", "04", "05", 
#                                     "06", "07", "08", "09", "10")),
#    skin_type = factor(skin_type, levels = c("LE", "NL", "SK")), 
#    conc_for_log = ifelse(conc_corrected > 0 & !is.na(conc_corrected), conc_corrected, NA_real_),
#    log_conc = log(conc_for_log), # Natural log; NA for non-positive or NA conc_corrected
#    visit_numeric = as.numeric(as.character(visit))
#  )
#
#nmf_long_noIDs <- nmf_long %>% select(visit, skin_type, feature, conc_for_log, log_conc, below_LOD)
#
##Perform pairwise comparisons between skin types 
#
#skin_type_comparisons <- nmf_long %>%
#  filter(!is.na(conc_corrected)) %>%
#  group_by(feature, visit) %>%
#  do({
#    data <- .
#    # Check if we have paired data (both LE and NL for same patients)
#    paired_patients <- data %>%
#      group_by(study_id) %>%
#      summarise(has_both = all(c("LE", "NL") %in% skin_type)) %>%
#      filter(has_both) %>%
#      pull(study_id)
#    
#    if (length(paired_patients) >= 5) {
#      paired_data <- data %>%
#        filter(study_id %in% paired_patients) %>%
#        select(study_id, skin_type, conc_corrected) %>%
#        pivot_wider(names_from = skin_type, values_from = conc_corrected) %>%
#        filter(!is.na(LE), !is.na(NL))
#      
#      if (nrow(paired_data) >= 5) {
#        test_result <- t.test(paired_data$LE, paired_data$NL, paired = TRUE)
#        tibble(
#          test_type = "paired_t_test",
#          n_pairs = nrow(paired_data),
#          mean_diff_LE_minus_NL = test_result$estimate,
#          t_statistic = test_result$statistic,
#          p_value = test_result$p.value,
#          ci_lower = test_result$conf.int[1],
#          ci_upper = test_result$conf.int[2]
#        )
#      } else {
#        # Fallback to unpaired test if insufficient paired data
#        le_data <- data$conc_corrected[data$skin_type == "LE"]
#        nl_data <- data$conc_corrected[data$skin_type == "NL"]
#        
#        if (length(le_data) >= 3 && length(nl_data) >= 3) {
#          test_result <- t.test(le_data, nl_data)
#          tibble(
#            test_type = "unpaired_t_test",
#            n_pairs = NA,
#            mean_diff_LE_minus_NL = test_result$estimate[1] - test_result$estimate[2],
#            t_statistic = test_result$statistic,
#            p_value = test_result$p.value,
#            ci_lower = test_result$conf.int[1],
#            ci_upper = test_result$conf.int[2]
#          )
#        } else {
#          tibble(
#            test_type = "insufficient_data",
#            n_pairs = NA,
#            mean_diff_LE_minus_NL = NA,
#            t_statistic = NA,
#            p_value = NA,
#            ci_lower = NA,
#            ci_upper = NA
#          )
#        }
#      }
#    } else {
#      # Fallback to unpaired test if insufficient paired data
#      le_data <- data$conc_corrected[data$skin_type == "LE"]
#      nl_data <- data$conc_corrected[data$skin_type == "NL"]
#      
#      if (length(le_data) >= 3 && length(nl_data) >= 3) {
#        test_result <- t.test(le_data, nl_data)
#        tibble(
#          test_type = "unpaired_t_test",
#          n_pairs = NA,
#          mean_diff_LE_minus_NL = test_result$estimate[1] - test_result$estimate[2],
#          t_statistic = test_result$statistic,
#          p_value = test_result$p.value,
#          ci_lower = test_result$conf.int[1],
#          ci_upper = test_result$conf.int[2]
#        )
#      } else {
#        tibble(
#          test_type = "insufficient_data",
#          n_pairs = NA,
#          mean_diff_LE_minus_NL = NA,
#          t_statistic = NA,
#          p_value = NA,
#          ci_lower = NA,
#          ci_upper = NA
#        )
#      }
#    }
#  }) %>%
#  ungroup() %>%
#  group_by(feature) %>%
#  mutate(
#    padj = p.adjust(p_value, "fdr")
#  ) %>%
#  ungroup()
#
#
## Export data without identifiers
#write_delim(skin_type_comparisons, file.path(tab_dir, "nmf", "skin_type_pairwise_results_NoIDs.csv"))
#write_delim(nmf_long_noIDs, file.path(tab_dir, "nmf", "df_nmf_long_noIDs.csv"))
#-------------------------------------------------------------------------

#Import Data 

skin_type_comparisons <- read_delim(file.path(tab_dir, "nmf", "skin_type_pairwise_results_NoIDs.csv"))
nmf_long_noIDs <- read_delim(file.path(tab_dir, "nmf", "df_nmf_long_noIDs.csv"))

# Filter data for plotting
nmf_plot_data <- nmf_long_noIDs %>% 
  filter(!is.na(log_conc) & below_LOD == FALSE)

# Calculate mean and SD for control group (SK) across all visits
control_stats <- nmf_plot_data %>%
  filter(feature == "totalNMF", skin_type == "SK") %>%
  summarize(
    mean_log_conc = mean(log_conc, na.rm = TRUE),
    sd_log_conc = sd(log_conc, na.rm = TRUE)
  )

# Set up annotation for totalNMF plot
df_total_nmf_annot <- nmf_plot_data %>% 
  filter(feature == "totalNMF") %>% 
  group_by(visit, feature) %>% 
  summarize(y_pos = max(log_conc, na.rm = TRUE) + 0.2) %>% 
  left_join(skin_type_comparisons, by = c("visit", "feature")) %>% 
  mutate(
    signif = case_when(
      padj < 0.001 ~ "***",
      padj < 0.01 ~ "**",
      padj < 0.05 ~ "*",
      TRUE ~ ""
  )
)

# Create total NMF plot (top)
fig_total_nmf <- nmf_plot_data %>%
 filter(feature == "totalNMF" & !skin_type == "SK") %>%
 ggplot(aes(x = visit, y = log_conc, color = skin_type)) +
 geom_vline(xintercept = 5.5, linetype = "dashed", 
   color = "gray80", alpha = 0.7) +
 geom_point(alpha = 0.4, size = 1.5, position = position_jitter(width = 0.2, seed = 123)) +
 geom_smooth(aes(group = skin_type), method = "loess", se = TRUE, alpha = 0.2, span = 0.8, linewidth = 1.2) +
 # Control group mean (dashed, bold)
 geom_hline(yintercept = control_stats$mean_log_conc, linetype = "dashed", color = "black", size = 1.2) +
 # Control group SD (dotted, thin)
 #geom_hline(yintercept = control_stats$mean_log_conc - control_stats$sd_log_conc, 
 #  linetype = "dotted", color = "black", size = 0.8) +
 #geom_hline(yintercept = control_stats$mean_log_conc + control_stats$sd_log_conc, 
 #  linetype = "dotted", color = "black", size = 0.8) +
 # Annotate mean line
 #annotate("text", x = 1, y = control_stats$mean_log_conc, label = "Control Mean", 
 #         vjust = -1, hjust = 0, color = "black", size = 4, fontface = "bold") +
 scale_color_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
 scale_x_discrete(expand = expansion(add = 0.7)) +
 geom_text(
   data = df_total_nmf_annot,
   aes(x = factor(visit), y = y_pos, label = signif),
   inherit.aes = FALSE,
   size = 7
 ) +
 labs(
   title = "Natural Moisturizing Factor (NMF)",
   x = "Study Visit",
   y = "Normalized NMF Concentration",
   color = "Skin Type", 
   caption = "Dashed line represents mean of the control (non-AD) group"
 ) +
 theme_minimal(base_size = 10) +
 theme(
   plot.title = element_text(size = 11, face = "bold", hjust = 0.5, margin = margin(b = 15)),
   axis.title = element_text(size = 11, face = "bold"),
   axis.text = element_text(size = 11),
   axis.text.x = element_text(angle = 45, hjust = 1),
   legend.position = c(0.9,0.28),
   legend.title = element_text(size = 10, face = "bold"),
   legend.text = element_text(size = 9),
   panel.grid.minor = element_blank(),
   panel.grid.major = element_line(color = "gray90"),
   plot.margin = margin(t = 10, r = 20, b = 10, l = 20))


# Export the final figure  ===================================================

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
  fig_total_nmf
)

p.final <- arrangeGrob(grobs = g, layout_matrix = lay)

p <- as_ggplot(p.final) +
  cowplot::draw_plot_label(
    label = c("A", "B", "C", "D"), 
    x = c(0, 0.5, 0.5, 0.5), 
    y = c(1, 1, 0.67, 0.32)
  )

ggsave(filename = file.path(fig_dir, "Fig2_Manu_NoIDs.png"),
       p, width = 13, height = 12, bg = "white")
