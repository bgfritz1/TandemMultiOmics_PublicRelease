#======================================================================
# FIGURE 5: TCR Analysis Figure 
#======================================================================
source(paste0(here::here(), "/scripts/00_config.R"))

# GDPR Sensitive -------------------------------------------
# mixcr_qc <- read_delim(file_paths[["mixcr_qc"]])
# mixcr_clone <- read_delim(file_paths[["mixcr_data"]]) 
# meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))
# rna_key <- read_delim(file_paths[["rna_key"]])

# # Add patient metadata
# mixcr_qc <- mixcr_qc %>% 
#   mutate(sample = standardizeNames(.$sample, type = "rna", rna_key = rna_key)) %>% 
#   left_join(meta, by = "sample") 

# # Standardize sample names and add metadata
# mixcr_clone <- mixcr_clone %>% 
#   mutate(sample = standardizeNames(.$sample, type = "rna", rna_key = rna_key)) %>% 
#   left_join(meta, by = "sample")

# # Preprocess QC data with calculated metrics
# df_qc <- mixcr_qc %>%
#   # Calculate overall metrics
#   mutate(
#     visit_num = as.numeric(visit),
#     visit_rel = as.numeric(visit_rel),
    
#     #Calculate CPM for the different TCR types
#     cpm_TRA = (n_TRA / n_processed) * 1e6,
#     cpm_TRAD = ifelse(is.na(n_TRAD), 0, (n_TRAD / n_processed) * 1e6),
#     cpm_TRB = (n_TRB / n_processed) * 1e6,
#     cpm_TRG = (n_TRG / n_processed) * 1e6,
#     cpm_TRD = ifelse(is.na(n_TRD), 0, (n_TRD / n_processed) * 1e6),
#     cpm_IGH = (n_IGH / n_processed) * 1e6,
#     cpm_IGK = (n_IGK / n_processed) * 1e6,
    
#     # Calculate TCR proportions
#     tcr_cpm =  (n_aligned / n_processed) * 1e6,

#     # Calculate alpha-beta vs gamma-delta ratio
#     alphabeta_cpm = (cpm_TRA + ifelse(is.na(cpm_TRAD), 0, cpm_TRAD) + cpm_TRB),
#     gammadelta_cpm = (cpm_TRG + ifelse(is.na(cpm_TRD), 0, cpm_TRD)),
#     ab_gd_ratio = alphabeta_cpm / gammadelta_cpm  
#     # Add small value to avoid division by zero
#   )

# # Create long-format dataset for chain proportions
# df_chains <- df_qc %>%
#   select(sample, study_id, visit, visit_rel, study_period, skin_type, 
#          starts_with("cpm_"), tcr_cpm) %>%
#   pivot_longer(
#     cols = starts_with("cpm_"),
#     names_to = "chain_type",
#     values_to = "cpm"
#   ) %>%
#   mutate(
#     chain_type = str_replace(chain_type, "cpm_", ""),
#     chain_group = case_when(
#       chain_type %in% c("TRA", "TRB") ~ "alpha/beta \nchains",
#       chain_type %in% c("TRG", "TRD") ~ "gamma/delta \nchains",
#       chain_type %in% c("IGH", "IGK") ~ "immunoglobulin \n(IgH, IgK)",
#       chain_type %in% c("TRAD") ~ "alpha/delta",
#       TRUE ~ "Other"
#     )
#   )

# # TCR proportions 

# df_tcr_prop <-
# df_chains %>%
#   filter(!chain_group == "alpha/delta") %>% 
#   group_by(sample, study_period, study_id, visit, skin_type, chain_group) %>%
#   # Summarize proportions into alpha/beta, gamma/delta groups
#   summarize(sum_group = sum(cpm), .drop = TRUE) %>% 
#   ungroup()


# # Shannon Diversity 

# diversity_by_patient <- mixcr_clone %>%
#   filter(!is.na(CloneType)) %>%
#   group_by(sample, study_id, visit_rel, skin_type, study_period, CloneType) %>%
#   summarize(
#     # Count number of unique clones
#     n_unique_clones = n_distinct(cloneId),
#     # Shannon diversity (accounts for abundance)
#     shannon_diversity = -sum((readCount/sum(readCount)) * log(readCount/sum(readCount))),
#     # Simpson diversity (probability that two randomly selected sequences are different)
#     simpson_diversity = 1 - sum((readCount/sum(readCount))^2),
#     # Richness (total number of clones)
#     richness = n(),
#     # Evenness (how evenly distributed the clones are)
#     evenness = shannon_diversity / log(richness),
#     # Total reads for this clone type
#     total_reads = sum(readCount),
#     .groups = "drop"
#   ) %>%
#   # Filter out samples with very low counts which might bias diversity metrics
#   filter(total_reads >= 10, richness >= 3)


# # Remove Identifiers 
# df_tcr_prop_noIDs <- df_tcr_prop %>% select(!sample)

# df_qc_noIDs <- df_qc %>% 
#   select(starts_with("cpm_"),tcr_cpm, visit, visit_rel, skin_type, study_period)

# df_diversity_noIDs <- diversity_by_patient %>% select(!sample, !study_id)

# write_delim(df_tcr_prop_noIDs,  file.path(tab_dir, "mixcr", "df_tcr_prop_noIDs.csv"))
# write_delim(df_qc_noIDs, file.path(tab_dir, "mixcr", "df_qc_noIDs.csv"))
# write_delim(df_diversity_noIDs, file.path(tab_dir, "mixcr", "df_diversity_noIDs.csv"))
#-----------------------------------------------------------------

#Import non-GDPR data 
df_qc_noIDs <- read_delim(file.path(tab_dir, "mixcr", "df_qc_noIDs.csv"))
df_tcr_prop_noIDs <- read_delim(file.path(tab_dir, "mixcr", "df_tcr_prop_noIDs.csv"))
df_diversity_noIDs <- read_delim(file.path(tab_dir, "mixcr", "df_diversity_noIDs.csv"))
tcr_model_results <- read_delim(file.path(tab_dir, "mixcr", "tcr_model_results.csv"))


# Remove extreme outliers for better visualization (99th percentile cutoff)
cpm_max <- quantile(df_qc_noIDs$tcr_cpm, 0.99, na.rm = TRUE)
df_qc_noIDs <- df_qc_noIDs %>% filter(tcr_cpm < cpm_max)
df_tcr_prop_noIDs  <- df_tcr_prop_noIDs  %>% filter(sum_group < cpm_max)

#Set custom theme 
custom_theme <- theme_minimal() +
  theme(
    text = element_text(family = "Arial", size = 12),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5),
    axis.title = element_text(size = 11, face = "bold"),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9),
    legend.position = "bottom",
    legend.box = "horizontal",
    strip.text = element_text(size = 10, face = "bold"),
    strip.background = element_rect(fill = "grey95", color = NA),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = "grey80", size = 0.5)
  )

# Common color scheme
skin_type_colors <- c("LE" = "#d01816", "NL" = "#13c0be", "SK" = "#5fc000")
period_colors <- c("flare" = "#E64B35", "treatment" = "#4DBBD5")
chain_colors <- c("TRA" = "#3C5488", "TRB" = "#00A087", "TRG" = "#F39B7F", "TRD" = "#8491B4", "TRAD" = "#91D1C2")
chain_group_colors <- c(
  "alpha/beta \nchains" = "#3C5488", 
  "gamma/delta \nchains" = "#F39B7F", 
  "immunoglobulin \n(IgH, IgK)" = "#00A087")

# A. TCR Abundance by Skin Type---------------------------------------------------------------

# Create position objects
pd_points <- position_dodge(width = 0.3)
pd_box <- position_dodge2(width = 0.75)

plt_tcr_abundance <- df_qc_noIDs %>%
  filter(skin_type %in% c("LE", "NL", "SK")) %>%
  ggplot(aes(x = skin_type, y = tcr_cpm, 
             fill = skin_type)) +
  # Add boxplot first (at the bottom layer)
  geom_boxplot(aes(group = skin_type), 
               position = pd_box, 
               alpha = 0.5,    # More transparent
               outlier.shape = NA,  # Hide outliers since we're showing individual points
              ) +
  # Add lines
  geom_line(position = pd_points, 
            color = "gray40", 
            alpha = 0.7) +
  # Add points on top
  geom_jitter(width = 0.12,
             size = 2.5, 
             shape = 21, 
             color = "black", 
             stroke = 0.5) +
  facet_grid(cols = vars(study_period), scales = "free_x", space = "free_x") +
  scale_fill_manual(values = skin_type_colors) +
  labs(
    title = "TCR Abundance by Skin Type",
    x = NULL,
    y = "TCR counts per million reads (CPM)",
    fill = "Skin Type"
  ) +
  custom_theme +
  theme(legend.position = "right",
        axis.title.y = element_text(margin = margin(r = 5)))

# B.TCR Chain Composition----------------------------------------------------------------

plt_tcr_prop <- 
  # FIXED: Added fill aesthetic properly in the main ggplot call
  ggplot(df_tcr_prop_noIDs, aes(x = skin_type, y = sum_group, fill = chain_group)) +
  # Add boxplot first (at the bottom layer)
  geom_boxplot(aes(group = interaction(skin_type, chain_group), color = chain_group),
               position = position_dodge(width = 1),
               alpha = 0.5,    # More transparent
               outlier.shape = NA,  # Hide outliers since we're showing individual points
               ) +
  # Add points on top
  geom_point(aes(group = interaction(skin_type, chain_group)),
             position = position_jitterdodge(dodge.width = 1, jitter.width = 0.1),
             size = 1,
             shape = 21,
             color = "black",
             stroke = 0.5) +
  facet_grid(cols = vars(study_period), rows = vars(chain_group), scales = "free", space = "free_x") +
  scale_fill_manual(values = chain_group_colors) +
  scale_color_manual(values = chain_group_colors) + 
  labs(
    title = "TCR Chain Group Proportions by Skin Type",  # Fixed title to match content
    x = NULL,
    y = "Counts per million reads (CPM)",  # Fixed y-axis label to reflect proportion data
    fill = "Chain Group",
    color = "Chain Group"
  ) +
  custom_theme +
  theme(legend.position = "right",
        axis.title.y = element_text(margin = margin(r = 5)))


#C. TCR Clonal Diversity 

plt_tcr_diversity <- df_diversity_noIDs %>%
  filter(CloneType %in% c("TRA", "TRB"), skin_type %in% c("LE", "NL")) %>%
  ggplot(aes(x = skin_type, y = shannon_diversity, fill = skin_type)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.6) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.4, size = 1) +
  facet_grid(CloneType ~ study_period, scales = "free") +
  scale_fill_manual(values = SkinTypeCols) +
  labs(
    title = "TCR Clone Diversity",
    x = NULL,
    y = "Shannon Diversity Index",
    fill = "Skin Type"
  ) +
  custom_theme +
  theme(legend.position = "right",
        axis.title.y = element_text(margin = margin(r = 5)))

# D.TCR Clonal Diversity (Longituindal) --------------------------------------------------------------------

plt_tcr_longitudinal <- df_diversity_noIDs %>%
  filter(CloneType %in% c("TRA", "TRB") & !study_period == "control") %>%
  mutate(
    CloneType = recode(CloneType,
      "TRA" = "TCR~bold(alpha)~chain",
      "TRB" = "TCR~bold(beta)~chain"
    ),
    study_period = factor(study_period, 
                        levels = c("flare", "treatment"),
                        labels = c("Flare Period", "Treatment Period")),
    skin_type = factor(skin_type,
                      levels = c("LE", "NL"))
  ) %>%
  ggplot(
    aes(
      x = visit_rel,
      y = shannon_diversity,
      color = skin_type,
      fill = skin_type
    )
  ) +
  # Add smoothed trend lines with confidence intervals
  geom_smooth(aes(group = skin_type),
              method = "loess", 
              se = TRUE, 
              linewidth = 1.2,
              alpha = 0.15) +  
  facet_grid(CloneType ~ study_period, labeller = labeller(CloneType = label_parsed)) +
  ylim(2, 4) +
  scale_color_manual(values = SkinTypeCols) +
  scale_fill_manual(values = SkinTypeCols) + 
  theme_minimal(base_size = 12) +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor = element_line(color = "gray95", linewidth = 0.2),
    panel.border = element_rect(color = "gray80", fill = NA, linewidth = 0.5),    
    strip.background = element_rect(fill = "gray95", color = "gray80"),
    strip.text = element_text(face = "bold", size = 11, color = "gray20"),
    axis.title = element_text(face = "bold", size = 11),
    axis.text = element_text(size = 10),
    axis.ticks = element_line(color = "gray70"),
    legend.position = "bottom",
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA),
    legend.title = element_text(face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.margin = margin(15, 15, 15, 15),
    axis.title.y = element_text(margin = margin(r = 5))
  ) +
  labs(
    title = "T-Cell Receptor Diversity Over Time",
    x = "Visit (relative timepoint)",
    y = "Shannon Diversity Index",
    color = "Skin Type",
    fill = "Skin Type"
  )

# E. Stat Model Results --------------------------------------------------------------------

plt_model_effects <- tcr_model_results %>%
  filter(!term %in% c("(Intercept)")) %>%
  mutate(
    term = factor(term, levels = c("visit_rel", "skin_typeNL", "visit_rel:skin_typeNL")),
    term_label = case_when(
      term == "visit_rel" ~ "Time Effect",
      term == "skin_typeNL" ~ "Skin Type (NL vs LE)",
      term == "visit_rel:skin_typeNL" ~ "Time x Skin Type",
      TRUE ~ as.character(term)
    )
  ) %>%
  ggplot(aes(x = estimate, y = term_label, color = period)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbarh(aes(xmin = estimate - 1.96 * std.error, 
                     xmax = estimate + 1.96 * std.error),
                 position = position_dodge(width = 0.5), height = 0.2) +
  geom_text(aes(label = significance, x = estimate + 1.96 * std.error + 0.1),
            position = position_dodge(width = 0.5)) +
  scale_color_manual(values = period_colors) +
  labs(
    title = "Statistical Model Effects",
    x = "Estimate (95% CI)",
    y = NULL,
    color = "Study Period"
  ) +
  custom_theme






# E. Model Effects 
plt_model_effects <- tcr_model_results %>%
  filter(!term %in% c("(Intercept)")) %>%
  mutate(
    term = factor(term, levels = c("visit_rel", "skin_typeNL", "visit_rel:skin_typeNL")),
    term_label = case_when(
      term == "visit_rel" ~ "Time Effect",
      term == "skin_typeNL" ~ "Skin Type (NL vs LE)",
      term == "visit_rel:skin_typeNL" ~ "Time x Skin Type",
      TRUE ~ as.character(term)
    )
  ) %>%
  ggplot(aes(x = estimate, y = term_label, color = period)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbarh(aes(xmin = estimate - 1.96 * std.error, 
                     xmax = estimate + 1.96 * std.error),
                 position = position_dodge(width = 0.5), height = 0.2) +
  geom_text(aes(label = significance, x = estimate + 1.96 * std.error + 0.1),
            position = position_dodge(width = 0.5)) +
  scale_color_manual(values = period_colors) +
  labs(
    title = "Statistical Model Effects",
    x = "Estimate (95% CI)",
    y = NULL,
    color = "Study Period"
  ) +
  custom_theme


# Make the final plot 

lay <- rbind(
  c(1,1,2,2),
  c(3,3,4,4),
  c(5,5,5,5)
)

#Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

#Convert heatmaps to grobs 
g <- list(
  plt_tcr_abundance,
  plt_tcr_prop,
  plt_tcr_diversity,
  plt_tcr_longitudinal, 
  plt_model_effects
)

p.final <- arrangeGrob(grobs=g, layout_matrix = lay)

p <- as_ggplot(p.final) +
  cowplot::draw_plot_label(
    label = c("A", "B", "C", "D", "E"), 
    x = c(0, 0.45, 0, 0.45, 0), 
    y = c(1, 1, 0.67, 0.67, 0.33)
  )

# Save the consolidated main figure
#ggsave(file.path(output_dir, "Main_TCR_Analysis_Figure.pdf"), 
#       main_figure, width = 12, height = 14, units = "in", dpi = 300)
ggsave(file.path(fig_dir, "Fig5_Manu_NoIDs.png"), 
       p, width = 12, height = 14, units = "in", dpi = 300)



