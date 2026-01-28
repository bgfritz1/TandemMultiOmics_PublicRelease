## ---------------------------------------
##
## Script name: Improved_MixcrAnalysis.R
##
## Purpose of script:
## Comprehensive analysis of T-cell receptor repertoires in AD patients
## across flare and treatment periods using MixCR data
##
## Author: Blaine Fritz
##
## Date Created: 2025-04-16
##
## Email: bgfritz@sund.ku.dk
##
## ---------------------------------------

# Setup ------------------------------------------------------
rm(list = ls()) #Clear the environment

# Configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))
source(paste0(here::here(), "/scripts/figures/FigureFunctions.R"))

library(ggpubr)
library(cowplot)
library(immunarch)
library(scales)
library(reshape2)
library(broom.mixed)
library(viridis)
library(ggsci)
library(patchwork)

# Create output directory for figures if it doesn't exist
output_dir <- file.path(fig_dir, "mixcr")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# Import Data ---------------------------------------------------------------
message("Importing data...")
mixcr_clone <- read_delim(file_paths[["mixcr_data"]])
mixcr_qc <- read_delim(file_paths[["mixcr_qc"]])
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))
rna_key <- read_delim(file_paths[["rna_key"]])

# Standardize and merge data -----------------------------------------------
message("Standardizing sample names and merging metadata...")

# Standardize sample names and add metadata
mixcr_clone <- mixcr_clone %>% 
  mutate(sample = standardizeNames(.$sample, type = "rna", rna_key = rna_key)) %>% 
  left_join(meta, by = "sample")

mixcr_qc <- mixcr_qc %>% 
  mutate(sample = standardizeNames(.$sample, type = "rna", rna_key = rna_key)) %>% 
  left_join(meta, by = "sample") 

# Keep only samples also used in RNA analysis
mixcr_clone <- mixcr_clone %>% filter(sample %in% meta$sample)
mixcr_qc <- mixcr_qc %>% filter(sample %in% meta$sample)

# Preprocess data -----------------------------------------------
message("Preprocessing data...")

# Chain types of interest for T-cell receptors
tcr_chains <- c("TRA", "TRAD", "TRB", "TRG", "TRD")

# Preprocess QC data with calculated metrics
df_qc <- mixcr_qc %>%
  # Calculate overall metrics
  mutate(
    visit_num = as.numeric(visit),
    visit_rel = as.numeric(visit_rel),
    
    #Calculate CPM for the different TCR types
    cpm_TRA = (n_TRA / n_processed) * 1e6,
    cpm_TRAD = ifelse(is.na(n_TRAD), 0, (n_TRAD / n_processed) * 1e6),
    cpm_TRB = (n_TRB / n_processed) * 1e6,
    cpm_TRG = (n_TRG / n_processed) * 1e6,
    cpm_TRD = ifelse(is.na(n_TRD), 0, (n_TRD / n_processed) * 1e6),
    cpm_IGH = (n_IGH / n_processed) * 1e6,
    cpm_IGK = (n_IGK / n_processed) * 1e6,
    
    # Calculate TCR proportions
    tcr_cpm =  (n_aligned / n_processed) * 1e6,

    # Calculate alpha-beta vs gamma-delta ratio
    alphabeta_cpm = (cpm_TRA + ifelse(is.na(cpm_TRAD), 0, cpm_TRAD) + cpm_TRB),
    gammadelta_cpm = (cpm_TRG + ifelse(is.na(cpm_TRD), 0, cpm_TRD)),
    ab_gd_ratio = alphabeta_cpm / gammadelta_cpm  
    # Add small value to avoid division by zero
  )

# Remove extreme outliers for better visualization (99th percentile cutoff)
cpm_max <- quantile(df_qc$tcr_cpm, 0.99, na.rm = TRUE)
df_qc <- df_qc %>% filter(tcr_cpm < cpm_max)

# Create long-format dataset for chain proportions
df_chains <- df_qc %>%
  select(sample, study_id, visit, visit_rel, study_period, skin_type, 
         starts_with("cpm_"), tcr_cpm) %>%
  pivot_longer(
    cols = starts_with("cpm_"),
    names_to = "chain_type",
    values_to = "cpm"
  ) %>%
  mutate(
    chain_type = str_replace(chain_type, "cpm_", ""),
    chain_group = case_when(
      chain_type %in% c("TRA", "TRB") ~ "alpha/beta \nchains",
      chain_type %in% c("TRG", "TRD") ~ "gamma/delta \nchains",
      chain_type %in% c("IGH", "IGK") ~ "immunoglobulin \n(IgH, IgK)",
      chain_type %in% c("TRAD") ~ "alpha/delta",
      TRUE ~ "Other"
    )
  )

# Calculate clone counts by chain type (with corrected clone counting)
message("Calculating TCR clone metrics...")
tcr_clone_stats <- mixcr_clone %>% 
  filter(grepl("TR", CloneType)) %>%  # Focus on TCR chains
  group_by(sample, CloneType) %>% 
  summarize(
    n_unique_clones = n(),     # Number of distinct clones (rows)
    n_clones = sum(readCount), # Total reads for all clones (sum of readCount)
    .groups = "drop"
  ) %>%
  left_join(meta, by = "sample") %>%
  mutate(
    visit_num = as.numeric(visit),
    visit_rel = as.numeric(visit_rel)
  )

# Analysis 1: Global Immune Repertoire Metrics ----------------------------
message("Analyzing global TCR metrics...")

# Model 1: Mixed effects models for TCR abundance by study period
model_tcr_flare <- lmerTest::lmer(
  log2(tcr_cpm + 1) ~ visit_rel * skin_type + (1|study_id), 
  data = df_qc %>% filter(study_period == "flare", skin_type %in% c("LE", "NL"))
)

model_tcr_treat <- lmerTest::lmer(
  log2(tcr_cpm + 1) ~ visit_rel * skin_type + (1|study_id), 
  data = df_qc %>% filter(study_period == "treatment", skin_type %in% c("LE", "NL"))
)

# Extract model results
tcr_model_results <- bind_rows(
  broom.mixed::tidy(model_tcr_flare) %>% mutate(period = "flare"),
  broom.mixed::tidy(model_tcr_treat) %>% mutate(period = "treatment")
) %>%
  filter(effect == "fixed") %>%
  select(period, term, estimate, std.error, statistic, p.value) %>%
  mutate(
    significance = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01 ~ "**", 
      p.value < 0.05 ~ "*",
      p.value < 0.1 ~ ".",
      TRUE ~ ""
    )
  )

# Analysis 2: T-cell Clone Counts Analysis ----------------------------
message("Analyzing TCR clone counts...")

# Model TCR clone counts over time by period and chain type
tcr_clone_models <- list()

for (period in c("flare", "treatment")) {
  for (chain in c("TRA", "TRB")) {
    data_subset <- tcr_clone_stats %>% 
      filter(study_period == period, 
             CloneType == chain, 
             skin_type %in% c("LE", "NL"))
    
    if (nrow(data_subset) > 20) {  # Ensure sufficient data
      model <- tryCatch({
        lmerTest::lmer(log2(n_clones + 1) ~ visit_rel * skin_type + (1|study_id), 
                      data = data_subset)
      }, error = function(e) {
        # Fallback to simpler model if convergence issues
        lmerTest::lmer(log2(n_clones + 1) ~ visit_rel + skin_type + (1|study_id), 
                      data = data_subset)
      })
      
      tcr_clone_models[[paste(period, chain, sep="_")]] <- model
    }
  }
}

# Extract model results
tcr_clone_model_results <- lapply(names(tcr_clone_models), function(model_name) {
  model <- tcr_clone_models[[model_name]]
  parts <- strsplit(model_name, "_")[[1]]
  
  broom.mixed::tidy(model) %>%
    filter(effect == "fixed") %>%
    mutate(
      period = parts[1],
      chain = parts[2],
      significance = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01 ~ "**", 
        p.value < 0.05 ~ "*",
        p.value < 0.1 ~ ".",
        TRUE ~ ""
      )
    )
}) %>% bind_rows()

# Analysis 3 - Diversity 

# Analyze longitudinal diversity changes between clone types
# Calculate diversity metrics per patient, visit, and clone type

# First get all unique combinations to ensure we don't miss any
patient_visit_combos <- mixcr_clone %>%
  select(study_id, visit_rel, skin_type, study_period) %>%
  distinct()

# Calculate diversity metrics
diversity_by_patient <- mixcr_clone %>%
  filter(!is.na(CloneType)) %>%
  group_by(sample, study_id, visit_rel, skin_type, study_period, CloneType) %>%
  summarize(
    # Count number of unique clones
    n_unique_clones = n_distinct(cloneId),
    # Shannon diversity (accounts for abundance)
    shannon_diversity = -sum((readCount/sum(readCount)) * log(readCount/sum(readCount))),
    # Simpson diversity (probability that two randomly selected sequences are different)
    simpson_diversity = 1 - sum((readCount/sum(readCount))^2),
    # Richness (total number of clones)
    richness = n(),
    # Evenness (how evenly distributed the clones are)
    evenness = shannon_diversity / log(richness),
    # Total reads for this clone type
    total_reads = sum(readCount),
    .groups = "drop"
  ) %>%
  # Filter out samples with very low counts which might bias diversity metrics
  filter(total_reads >= 10, richness >= 3)

# Run mixed-effects models to test longitudinal changes in diversity
diversity_models <- lapply(c("TRA", "TRB"), function(clone_type) {
  # Flare period
  flare_model <- tryCatch({
    lmerTest::lmer(
      shannon_diversity ~ visit_rel * skin_type + (1|study_id),
      data = diversity_by_patient %>% 
        filter(CloneType == clone_type, study_period == "flare")
    )
  }, error = function(e) {
    # Fallback to simpler model if convergence issues
    lmerTest::lmer(
      shannon_diversity ~ visit_rel + skin_type + (1|study_id),
      data = diversity_by_patient %>% 
        filter(CloneType == clone_type, study_period == "flare")
    )
  })
  
  # Treatment period
  treat_model <- tryCatch({
    lmerTest::lmer(
      shannon_diversity ~ visit_rel * skin_type + (1|study_id),
      data = diversity_by_patient %>% 
        filter(CloneType == clone_type, study_period == "treatment")
    )
  }, error = function(e) {
    # Fallback to simpler model if convergence issues
    lmerTest::lmer(
      shannon_diversity ~ visit_rel + skin_type + (1|study_id),
      data = diversity_by_patient %>% 
        filter(CloneType == clone_type, study_period == "treatment")
    )
  })
  
  return(list(
    clone_type = clone_type,
    flare_model = flare_model,
    flare_summary = summary(flare_model),
    treat_model = treat_model,
    treat_summary = summary(treat_model)
  ))
})

names(diversity_models) <- c("TRA", "TRB")

# Extract model results for reporting
diversity_model_results <- lapply(names(diversity_models), function(clone_type) {
  model_data <- diversity_models[[clone_type]]
  
  # Extract flare period results
  flare_fixed <- as.data.frame(coef(summary(model_data$flare_model)))
  flare_fixed$term <- rownames(flare_fixed)
  flare_fixed$period <- "flare"
  
  # Extract treatment period results
  treat_fixed <- as.data.frame(coef(summary(model_data$treat_model)))
  treat_fixed$term <- rownames(treat_fixed)
  treat_fixed$period <- "treatment"
  
  # Combine and return
  results <- bind_rows(flare_fixed, treat_fixed)
  results$clone_type <- clone_type
  return(results)
}) %>% bind_rows()

# Paired T-test for manuscript 

rna_key <- read_delim(file.path(here::here(), "data/rna_sample_key.tsv"))

dat1 <- read_delim(file.path(base_dir, "data", "mixcr", "df_mixcr_qc.csv")) %>% 
  mutate(tcr_cpm =  (n_aligned / n_processed) * 1e6) %>%
  select(sample, tcr_cpm) %>% 
  left_join(rna_key, by = c("sample" = "rna_seq_id")) %>% 
  separate_wider_delim(sample_id, delim = "-", names = c(NA, "study_id", "visit", NA, "skin_type")) %>% 
  filter(skin_type %in% c("LE", "NL"))

df_diff <- dat1 %>%
  select(study_id, visit, skin_type, tcr_cpm) %>%
  pivot_wider(names_from = skin_type, values_from = tcr_cpm) %>%
  mutate(diff_LE_NL = LE - NL)

# Assuming df_diff is as previously created
t_test_results <- df_diff %>%
  group_by(visit) %>%
  filter(!is.na(LE) & !is.na(NL)) %>%
  summarise(
    t_test = list(t.test(LE, NL, paired = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    p.value = map_dbl(t_test, "p.value"),
    statistic = map_dbl(t_test, "statistic"), 
    padj = p.adjust(p.value)
  )


# Save model results
write_csv(diversity_model_results, file.path(tab_dir, "mixcr", "tcr_diversity_model_results.csv"))
write_csv(t_test_results,  file.path(tab_dir, "mixcr", "ttest_results.csv"))

# IMPROVED VISUALIZATIONS -----------------------------------------------------

# Set a consistent theme and color palette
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

# 1. IMPROVED KEY FIGURE: TCR ABUNDANCE BY SKIN TYPE ------------------------

# A. TCR Abundance by Skin Type

# Create position objects
pd_points <- position_dodge(width = 0.3)
pd_box <- position_dodge2(width = 0.75)

plot_tcr_abundance <- df_qc %>%
  filter(skin_type %in% c("LE", "NL", "SK")) %>%
  ggplot(aes(x = skin_type, y = tcr_cpm, 
             fill = skin_type, 
             group = interaction(study_id, visit))) +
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
  geom_point(position = pd_points, 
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

# B. TCR Chain Composition
plot_tcr_prop <-
df_chains %>%
  filter(!chain_group == "alpha/delta") %>% 
  group_by(sample, study_period, study_id, visit, skin_type, chain_group) %>%
  # Summarize proportions into alpha/beta, gamma/delta groups
  summarize(sum_group = sum(cpm), .drop = TRUE) %>%
  # FIXED: Added fill aesthetic properly in the main ggplot call
  ggplot(aes(x = skin_type, y = sum_group, fill = chain_group)) +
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
  facet_grid(cols = vars(study_period), rows = vars(chain_group), scales = "free_x", space = "free_x") +
  scale_fill_manual(values = chain_group_colors) +
  scale_color_manual(values = chain_group_colors) +  # Added color scale to match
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

# C. Longituindal TCR Diversity 


# Improved TCR diversity plot
plot_tcr_longitudinal <- diversity_by_patient %>%
  filter(CloneType %in% c("TRA", "TRB") & !study_period == "control") %>%
  mutate(
    # Create better labels for facets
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
  # Add individual patient lines with transparency
  geom_line(aes(group = interaction(study_id, skin_type)), 
            alpha = 0.15, 
            linewidth = 0.6) +
  
  # Add smoothed trend lines with confidence intervals
  geom_smooth(aes(group = skin_type),
              method = "loess", 
              se = TRUE, 
              linewidth = 1.2,
              alpha = 0.15) +
  
  # Facet by clone type and study period
  facet_grid(CloneType ~ study_period, labeller = labeller(CloneType = label_parsed)) +
  
  # Set y-axis limits
  ylim(2, 4) +
  
  # Define a modern color palette for skin types
  scale_color_manual(values = SkinTypeCols) +
  scale_fill_manual(values = SkinTypeCols) +
  
  # Customize the theme
  theme_minimal(base_size = 12) +
  theme(
    # Panel and background
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor = element_line(color = "gray95", linewidth = 0.2),
    panel.border = element_rect(color = "gray80", fill = NA, linewidth = 0.5),
    
    # Facet appearance
    strip.background = element_rect(fill = "gray95", color = "gray80"),
    strip.text = element_text(face = "bold", size = 11, color = "gray20"),
    
    # Axis formatting
    axis.title = element_text(face = "bold", size = 11),
    axis.text = element_text(size = 10),
    axis.ticks = element_line(color = "gray70"),
    
    # Legend
    legend.position = "bottom",
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA),
    legend.title = element_text(face = "bold"),
    
    # Plot title
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.margin = margin(15, 15, 15, 15),
    axis.title.y = element_text(margin = margin(r = 5))
  ) +
  
  # Labels
  labs(
    title = "T-Cell Receptor Diversity Over Time",
    x = "Visit (relative timepoint)",
    y = "Shannon Diversity Index",
    color = "Skin Type",
    fill = "Skin Type"
  )

# D. TCR Clonal Diversity (Improved)
plot_tcr_diversity <- diversity_by_patient %>%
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

# # C. Longitudinal TCR Abundance (Improved)
# plot_tcr_longitudinal <- df_qc %>%
#   filter(skin_type %in% c("LE", "NL")) %>%
#   ggplot(aes(x = visit_num, y = log2(total_TCR + 1), color = skin_type, group = interaction(study_id, skin_type))) +
#   geom_line(alpha = 0.15) +
#   geom_smooth(aes(group = skin_type), method = "loess", se = TRUE, linewidth = 1.2) +
#   geom_vline(xintercept = 5.5, linetype = "dashed", color = "gray40", linewidth = 0.7) +
#   annotate("rect", xmin = 0.5, xmax = 5.5, ymin = -Inf, ymax = Inf, fill = "#F8E7E7", alpha = 0.3) +
#   annotate("rect", xmin = 5.5, xmax = 10.5, ymin = -Inf, ymax = Inf, fill = "#E7EFF8", alpha = 0.3) +
#   annotate("text", x = 2.5, y = Inf, label = "Flare Period", vjust = 1.5, hjust = 0.5, size = 3.5) +
#   annotate("text", x = 8, y = Inf, label = "Treatment Period", vjust = 1.5, hjust = 0.5, size = 3.5) +
#   scale_color_manual(values = skin_type_colors) +
#   labs(
#     title = "C. Longitudinal TCR Abundance",
#     x = "Visit Number",
#     y = "log₂(TCR Read Count + 1)",
#     color = "Skin Type"
#   ) +
#   scale_x_continuous(breaks = 1:10) +
#   custom_theme

# E. Model Effects (Improved)
plot_model_effects <- tcr_model_results %>%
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

# COMBINED MAIN FIGURE
# Plot Layout
lay <- rbind(
  c(1,1,2,2),
  c(3,3,4,4),
  c(5,5,5,5)
)

#Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

#Convert heatmaps to grobs 
g <- list(
  plot_tcr_abundance,
  plot_tcr_prop,
  plot_tcr_diversity,
  plot_tcr_longitudinal, 
  plot_model_effects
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
ggsave(file.path(output_dir, "Main_TCR_Analysis_Figure.png"), 
       p, width = 12, height = 14, units = "in", dpi = 300)

# ADDITIONAL FIGURES (kept for detailed analysis) -------------------

# 1. Detailed TCR Abundance Analysis
detailed_abundance_figure <- (
  plot_tcr_abundance +
  labs(title = "A. TCR Read Abundance by Skin Type")
) / (
  df_qc %>%
  filter(skin_type %in% c("LE", "NL")) %>%
  ggplot(aes(x = visit_rel, y = tcr_cpm, color = skin_type)) +
  geom_point(alpha = 0.3) +
  geom_smooth(method = "loess", se = TRUE, linewidth = 1.2) +
  geom_vline(xintercept = 5.5, linetype = "dashed", color = "gray40") +
  scale_color_manual(values = skin_type_colors) +
  labs(
    title = "B. TCR Proportion of Total Immune Reads",
    x = "Visit",
    y = "TCR / Total Aligned Reads",
    color = "Skin Type"
  ) +
  custom_theme
) / (
  df_qc %>%
  filter(skin_type %in% c("LE", "NL")) %>%
  ggplot(aes(x = visit_num, y = log2(ab_gd_ratio), color = skin_type)) +
  geom_point(alpha = 0.3) +
  geom_smooth(method = "loess", se = TRUE, linewidth = 1.2) +
  geom_vline(xintercept = 5.5, linetype = "dashed", color = "gray40") +
  scale_color_manual(values = skin_type_colors) +
  labs(
    title = "C. alpha/beta vs gamma/delta T-cell Ratio",
    x = "Visit",
    y = "log₂(alpha/beta / gamma/delta ratio)",
    color = "Skin Type"
  ) +
  custom_theme
) +
  plot_layout(heights = c(1, 1, 1)) +
  plot_annotation(
    title = "Detailed TCR Abundance Analysis",
    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
  )

# 2. Detailed TCR Clonal Analysis
detailed_clonal_figure <- (
  tcr_clone_stats %>%
  filter(CloneType %in% c("TRA", "TRB"), skin_type %in% c("LE", "NL", "SK")) %>%
  ggplot(aes(x = skin_type, y = log2(n_unique_clones + 1), fill = skin_type)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.6) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.4, size = 1) +
  facet_grid(study_period ~ CloneType, scales = "free") +
  scale_fill_manual(values = skin_type_colors) +
  labs(
    title = "A. Number of Unique TCR Clones",
    x = NULL,
    y = "log₂(Unique Clones + 1)",
    fill = "Skin Type"
  ) +
  custom_theme
) / (
  tcr_clone_stats %>%
  filter(CloneType == "TRA", skin_type %in% c("LE", "NL")) %>%
  ggplot(aes(x = visit_num, y = log2(n_unique_clones + 1), color = skin_type, group = interaction(skin_type, study_id))) +
  geom_line(alpha = 0.2) +
  geom_smooth(aes(group = skin_type), method = "loess", se = TRUE, linewidth = 1.2) +
  geom_vline(xintercept = 5.5, linetype = "dashed", color = "gray40") +
  scale_color_manual(values = skin_type_colors) +
  labs(
    title = "B. TCR alpha Unique Clones Over Time",
    x = "Visit",
    y = "log2(Unique Clones + 1)",
    color = "Skin Type"
  ) +
  custom_theme +
  theme(legend.position = "right")
) / (
  tcr_clone_stats %>%
  filter(CloneType == "TRB", skin_type %in% c("LE", "NL")) %>%
  ggplot(aes(x = visit_num, y = log2(n_unique_clones + 1), color = skin_type, group = interaction(skin_type, study_id))) +
  geom_line(alpha = 0.2) +
  geom_smooth(aes(group = skin_type), method = "loess", se = TRUE, linewidth = 1.2) +
  geom_vline(xintercept = 5.5, linetype = "dashed", color = "gray40") +
  scale_color_manual(values = skin_type_colors) +
  labs(
    title = "C. TCR beta Unique Clones Over Time",
    x = "Visit",
    y = "log2(Unique Clones + 1)",
    color = "Skin Type"
  ) +
  custom_theme +
  theme(legend.position = "right")
) +
  plot_layout(heights = c(1, 0.8, 0.8)) +
  plot_annotation(
    title = "Detailed TCR Clonal Analysis",
    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
  )

# 3. Detailed Statistical Summary Figure
detailed_stats_figure <- (
  tcr_model_results %>%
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
    title = "A. TCR Abundance Model Effects",
    x = "Estimate (95% CI)",
    y = NULL,
    color = "Study Period"
  ) +
  custom_theme
) / (
  tcr_clone_model_results %>%
  filter(!term %in% c("(Intercept)")) %>%
  mutate(
    term = factor(term, levels = c("visit_rel", "skin_typeNL", "visit_rel:skin_typeNL")),
    term_label = case_when(
      term == "visit_rel" ~ "Time Effect",
      term == "skin_typeNL" ~ "Skin Type (NL vs LE)",
      term == "visit_rel:skin_typeNL" ~ "Time × Skin Type",
      TRUE ~ as.character(term)
    ),
    model = paste(chain, period)
  ) %>%
  filter(term %in% c("visit_rel", "skin_typeNL")) %>%  # Focus on main effects for clarity
  ggplot(aes(x = estimate, y = term_label, color = chain, shape = period)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbarh(aes(xmin = estimate - 1.96 * std.error, 
                     xmax = estimate + 1.96 * std.error),
                 position = position_dodge(width = 0.5), height = 0.2) +
  geom_text(aes(label = significance, x = estimate + 1.96 * std.error + 0.1),
            position = position_dodge(width = 0.5)) +
  scale_color_manual(values = chain_colors[1:2]) +
  scale_shape_manual(values = c("flare" = 16, "treatment" = 17)) +
  labs(
    title = "B. TCR Clone Count Model Effects",
    x = "Estimate (95% CI)",
    y = NULL,
    color = "Chain Type",
    shape = "Study Period"
  ) +
  custom_theme
) / (
  # Add summary of diversity model results
  diversity_model_results %>%
  filter(!grepl("Intercept", term)) %>%
  mutate(
    term_clean = case_when(
      term == "visit_rel" ~ "Time Effect",
      term == "skin_typeNL" ~ "Skin Type (NL vs LE)",
      term == "visit_rel:skin_typeNL" ~ "Time x Skin Type",
      TRUE ~ term
    ),
    significance = case_when(
      `Pr(>|t|)` < 0.001 ~ "***",
      `Pr(>|t|)` < 0.01 ~ "**", 
      `Pr(>|t|)` < 0.05 ~ "*",
      `Pr(>|t|)` < 0.1 ~ ".",
      TRUE ~ ""
    )
  ) %>%
  filter(term %in% c("visit_rel", "skin_typeNL")) %>%  # Focus on main effects for clarity
  ggplot(aes(x = Estimate, y = term_clean, color = clone_type, shape = period)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbarh(aes(xmin = Estimate - 1.96 * `Std. Error`, 
                     xmax = Estimate + 1.96 * `Std. Error`),
                 position = position_dodge(width = 0.5), height = 0.2) +
  geom_text(aes(label = significance, x = Estimate + 1.96 * `Std. Error` + 0.1),
            position = position_dodge(width = 0.5)) +
  scale_color_manual(values = chain_colors[1:2]) +
  scale_shape_manual(values = c("flare" = 16, "treatment" = 17)) +
  labs(
    title = "C. TCR Diversity Model Effects",
    x = "Estimate (95% CI)",
    y = NULL,
    color = "Chain Type",
    shape = "Study Period"
  ) +
  custom_theme
) +
  plot_layout(heights = c(0.8, 1, 1)) +
  plot_annotation(
    title = "Statistical Summary of TCR Effects",
    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
  )

# Save the detailed figures
ggsave(file.path(output_dir, "Detailed_TCR_Abundance.png"), 
       detailed_abundance_figure, width = 10, height = 12, units = "in", dpi = 300)

ggsave(file.path(output_dir, "Detailed_TCR_Clonal.png"), 
       detailed_clonal_figure, width = 10, height = 12, units = "in", dpi = 300)

ggsave(file.path(output_dir, "Detailed_TCR_Stats.png"), 
       detailed_stats_figure, width = 10, height = 12, units = "in", dpi = 300)

# Save model results as tables for reporting
if (!dir.exists(file.path(tab_dir, "mixcr/"))) {
  dir.create(file.path(tab_dir, "mixcr/"))
} 

write_csv(tcr_model_results, file.path(tab_dir, "mixcr", "tcr_abundance_model_results.csv"))
write_csv(tcr_clone_model_results, file.path(tab_dir, "mixcr", "tcr_clone_model_results.csv"))
write_csv(df_chains, file.path(tab_dir, "mixcr", "tcr_chain_counts_df.csv"))

message("Analysis complete! Main figure and detailed figures have been saved.")

# Print key findings summary
cat("\n============= KEY FINDINGS =============\n")

# TCR abundance differences between skin types
le_nl_diff <- tcr_model_results %>% 
  filter(term == "skin_typeNL") %>% 
  mutate(fold_change = 2^estimate)
cat("TCR abundance in LE vs NL skin:\n")
cat(sprintf("  - Flare period: %.2f-fold difference (p = %.4f)\n", 
            le_nl_diff$fold_change[le_nl_diff$period == "flare"],
            le_nl_diff$p.value[le_nl_diff$period == "flare"]))
cat(sprintf("  - Treatment period: %.2f-fold difference (p = %.4f)\n", 
            le_nl_diff$fold_change[le_nl_diff$period == "treatment"],
            le_nl_diff$p.value[le_nl_diff$period == "treatment"]))

# Temporal effects
time_effects <- tcr_model_results %>% filter(term == "visit_rel")
cat("\nTemporal changes in TCR abundance:\n")
cat(sprintf("  - Flare period: %.2f-fold change per visit (p = %.4f)\n", 
            2^time_effects$estimate[time_effects$period == "flare"],
            time_effects$p.value[time_effects$period == "flare"]))
cat(sprintf("  - Treatment period: %.2f-fold change per visit (p = %.4f)\n", 
            2^time_effects$estimate[time_effects$period == "treatment"],
            time_effects$p.value[time_effects$period == "treatment"]))

# TCR chain composition differences
chain_composition <- df_qc %>%
  filter(skin_type %in% c("LE", "NL")) %>%
  group_by(skin_type, study_period) %>%
  summarize(
    ab_ratio = mean(alphabeta_cpm / tcr_cpm, na.rm = TRUE),
    gd_ratio = mean(gammadelta_cpm / tcr_cpm, na.rm = TRUE),
    .groups = "drop"
  )
cat("\nTCR chain composition:\n")
cat("  - alpha/beta chain percentage:\n")
for (i in 1:nrow(chain_composition)) {
  cat(sprintf("    * %s skin, %s period: %.1f%%\n", 
              chain_composition$skin_type[i],
              chain_composition$study_period[i],
              chain_composition$ab_ratio[i] * 100))
}

# TCR clone count differences
clone_skin_diff <- tcr_clone_model_results %>% 
  filter(term == "skin_typeNL") %>%
  arrange(chain, period)
cat("\nTCR clone counts in LE vs NL skin:\n")
for (i in 1:nrow(clone_skin_diff)) {
  cat(sprintf("  - %s chains, %s period: %.2f-fold difference (p = %.4f)\n", 
              clone_skin_diff$chain[i],
              clone_skin_diff$period[i],
              2^clone_skin_diff$estimate[i],
              clone_skin_diff$p.value[i]))
}

# TCR clone count temporal changes
clone_time_effects <- tcr_clone_model_results %>% 
  filter(term == "visit_rel") %>%
  arrange(chain, period)
cat("\nTemporal changes in TCR clone counts:\n")
for (i in 1:nrow(clone_time_effects)) {
  cat(sprintf("  - %s chains, %s period: %.2f-fold change per visit (p = %.4f)\n", 
              clone_time_effects$chain[i],
              clone_time_effects$period[i],
              2^clone_time_effects$estimate[i],
              clone_time_effects$p.value[i]))
}

cat("=======================================\n")