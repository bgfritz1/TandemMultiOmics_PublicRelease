#------------------------------------------------------------------------------
# FIGURE 4: CYTOKINE ANALYSIS
#------------------------------------------------------------------------------
message("Generating Figure 4: Cytokine Analysis")

# Setup -----------------------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))
source(paste0(here::here(), "/scripts/figures/FigureFunctions.R"))
#------------------------------------------------------------------------------

# Import required data
cyto <- read_delim(file.path(tab_dir, "cyto", "cyto_preprocessed_long.csv"))
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))

# Source and run the cytokine analysis if results don't exist
if (!file.exists(file.path(rds_dir, "cytokine_results.rds"))) {
  source(paste0(here::here(), "/scripts/analysis/Cytokine_Analysis.R"))
  write_rds(cyto_res, file.path(rds_dir, "cytokine_results.rds"))
} else {
  cyto_res <- read_rds(file.path(rds_dir, "cytokine_results.rds"))
}

# Define plotting functions ---------------------------------------------------

#' Generate comprehensive cytokine analysis figures
#' 
#' @param cyto_results Results from analyzeCytokine function
#' @param out_dir Output directory for figures
#' @param width Figure width in inches
#' @param height Figure height in inches
#' @param dpi Resolution for saved figures
#' 
#' @return List of ggplot objects
generateCytokineFigures <- function(cyto_results, 
                                   out_dir = file.path(fig_dir, "cytokines"),
                                   width = 12, 
                                   height = 10, 
                                   dpi = 300) {
  
  # Create output directory if it doesn't exist
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  # Initialize list to store figures
  figures <- list()
  
  # --------------------------------------------------------------------------
  # 1. Sample Distribution Overview
  # --------------------------------------------------------------------------
  
  # Sample distribution by visit, skin type, and study period
  fig_sample_dist <- cyto_results$sample_distribution %>%
    mutate(
      visit = factor(visit, levels = c("01", "02", "03", "04", "05", 
                                       "06", "07", "08", "09", "10")),
      skin_type = factor(skin_type, levels = c("LE", "NL"))
    ) %>%
    ggplot(aes(x = visit, y = n_samples, fill = skin_type)) +
    geom_bar(stat = "identity", position = "dodge", alpha = 0.8) +
    geom_text(aes(label = n_samples), position = position_dodge(width = 0.9), 
              vjust = -0.3, size = 3) +
    facet_wrap(~ study_period, scales = "free_x", nrow = 1) +
    scale_fill_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
    labs(
      title = "Cytokine Sample Distribution",
      subtitle = "Number of samples by visit, skin type, and study period",
      x = "Visit",
      y = "Number of Samples",
      fill = "Skin Type"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5),
      legend.position = "bottom",
      strip.text = element_text(size = 10, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  figures$sample_distribution <- fig_sample_dist
  
  # --------------------------------------------------------------------------
  # 2. Cytokine Quality Metrics
  # --------------------------------------------------------------------------
  
  # Detection rates by cytokine and skin type
  fig_detection <- cyto_results$cytokine_quality %>%
    mutate(
      feature = reorder(feature, detection_rate_percent),
      skin_type = factor(skin_type, levels = c("LE", "NL"))
    ) %>%
    ggplot(aes(x = feature, y = detection_rate_percent, fill = skin_type)) +
    geom_bar(stat = "identity", position = "dodge", alpha = 0.8) +
    geom_text(aes(label = paste0(detection_rate_percent, "%")), 
              position = position_dodge(width = 0.9), 
              hjust = -0.1, size = 3) +
    coord_flip() +
    scale_fill_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
    labs(
      title = "Cytokine Detection Rates",
      subtitle = "Percentage of samples with detectable cytokine levels",
      x = "Cytokine",
      y = "Detection Rate (%)",
      fill = "Skin Type"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5),
      legend.position = "bottom"
    )
  
  figures$detection_rates <- fig_detection
  
  # Concentration ranges by cytokine
  fig_concentrations <- cyto_results$cytokine_quality %>%
    filter(skin_type == "LE") %>%  # Show one skin type to avoid redundancy
    mutate(feature = reorder(feature, median_concentration)) %>%
    ggplot(aes(x = feature, y = median_concentration)) +
    geom_point(size = 3, color = SkinTypeCols["LE"]) +
    geom_errorbar(aes(ymin = mean_concentration - (mean_concentration * coefficient_variation/100),
                      ymax = mean_concentration + (mean_concentration * coefficient_variation/100)),
                  width = 0.2, color = SkinTypeCols["LE"]) +
    scale_y_log10() +
    coord_flip() +
    labs(
      title = "Cytokine Concentration Ranges",
      subtitle = "Median concentration with coefficient of variation (Lesional skin)",
      x = "Cytokine",
      y = "Concentration (pg/μg protein, log scale)",
      caption = "Error bars represent CV around the mean"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5)
    )
  
  figures$concentrations <- fig_concentrations
  
  # --------------------------------------------------------------------------
  # 3. Mixed Effects Model Results
  # --------------------------------------------------------------------------
  
  # Prepare model results for visualization
  model_summary <- cyto_results$model_results %>%
    filter(term != "(Intercept)") %>%
    mutate(
      significant = ifelse(padj < 0.05, "Significant", "Non-significant"),
      term_clean = case_when(
        term == "visit_rel" ~ "Visit (Time)",
        term == "skin_typeNL" ~ "Skin Type (NL vs LE)",
        term == "study_periodtreatment" ~ "Period (Treatment vs Flare)",
        grepl(":", term) ~ gsub(":", " × ", term),
        TRUE ~ term
      )
    )
  
  # Forest plot of significant effects
  fig_forest <- model_summary %>%
    filter(padj < 0.05) %>%
    mutate(
      feature = reorder(feature, estimate),
      lower_ci = estimate - 1.96 * std.error,
      upper_ci = estimate + 1.96 * std.error
    ) %>%
    ggplot(aes(x = estimate, y = feature, color = term_clean)) +
    geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
    geom_errorbarh(aes(xmin = lower_ci, xmax = upper_ci), 
                   height = 0.2, position = position_dodge(width = 0.5)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    facet_wrap(~ term_clean, scales = "free_x") +
    labs(
      title = "Significant Cytokine Model Effects",
      subtitle = "Fixed effects estimates with 95% confidence intervals (FDR < 0.05)",
      x = "Effect Size (log scale)",
      y = "Cytokine",
      color = "Model Term"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5),
      legend.position = "none",
      strip.text = element_text(size = 9, face = "bold")
    ) +
    scale_color_brewer(palette = "Set2")
  
  figures$model_effects <- fig_forest
  
  # Heatmap of p-values for all effects
  pval_matrix <- model_summary %>%
    ungroup() %>%
    select(feature, term_clean, padj) %>%
    pivot_wider(names_from = term_clean, values_from = padj, values_fill = 1) %>%
    column_to_rownames("feature") %>%
    as.matrix()
  
  # Transform p-values for better visualization (-log10)
  pval_log <- -log10(pval_matrix)
  
  fig_pval_heatmap <- generate_heatmap(
    pval_log,
    column_title = "Mixed Effects Model Significance",
    name = "-log10(FDR)",
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    color_scheme = c("white", "yellow", "red"),
    num_breaks = 10
  )
  
  figures$pvalue_heatmap <- fig_pval_heatmap
  
  # --------------------------------------------------------------------------
  # 4. Longitudinal Profiles of Key Cytokines
  # --------------------------------------------------------------------------
  
  # Get top significant cytokines based on effect sizes
  top_cytokines <- model_summary %>%
    filter(padj < 0.05) %>%
    group_by(feature) %>%
    summarize(max_effect = max(abs(estimate))) %>%
    arrange(desc(max_effect)) %>%
    head(6) %>%
    pull(feature)
  
  # Prepare data for longitudinal plotting
  cyto_long <- cyto %>%
    filter(feature %in% top_cytokines) %>%
    left_join(meta, by = "sample") %>%
    filter(skin_type %in% c("LE", "NL")) %>%
    mutate(
      visit = factor(visit, levels = c("01", "02", "03", "04", "05", 
                                       "06", "07", "08", "09", "10")),
      skin_type = factor(skin_type, levels = c("LE", "NL")),
      log_conc = log10(conc + 0.001)  # Add small pseudocount
    )
  
  # Longitudinal profiles
  fig_profiles <- ggplot(cyto_long, aes(x = visit, y = log_conc, color = skin_type)) +
    geom_point(alpha = 0.3, size = 0.8, position = position_jitter(width = 0.2)) +
    geom_smooth(aes(group = skin_type), method = "loess", se = TRUE, alpha = 0.3) +
    facet_wrap(~ feature, scales = "free_y", nrow = 2) +
    geom_vline(xintercept = 5.5, linetype = "dashed", color = "gray60", alpha = 0.7) +
    scale_color_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
    labs(
      title = "Longitudinal Cytokine Profiles",
      subtitle = "Top 6 significantly affected cytokines over time",
      x = "Visit",
      y = "log10(Concentration + 0.001)",
      color = "Skin Type",
      caption = "Dashed line separates flare (visits 1-5) and treatment (visits 6-10) periods"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5),
      legend.position = "bottom",
      strip.text = element_text(size = 9, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  figures$longitudinal_profiles <- fig_profiles
  
  # --------------------------------------------------------------------------
  # 5. Patient Completeness Overview
  # --------------------------------------------------------------------------
  
  # Simple summary of data completeness
  completeness_summary <- data.frame(
    Metric = c("Patients with any paired visits", 
               "Patients with all paired visits",
               "Mean paired visits per patient",
               "Overall visit pairing rate (%)"),
    Value = c(
      cyto_results$patient_completeness$patients_with_any_paired_visits,
      cyto_results$patient_completeness$patients_with_all_paired_visits,
      cyto_results$patient_completeness$mean_paired_visits_per_patient,
      cyto_results$patient_completeness$overall_visit_pairing_rate
    )
  )
  
  fig_completeness <- ggplot(completeness_summary, aes(x = reorder(Metric, Value), y = Value)) +
    geom_bar(stat = "identity", fill = "#457B9D", alpha = 0.8) +
    geom_text(aes(label = Value), hjust = -0.1, size = 4) +
    coord_flip() +
    labs(
      title = "Data Completeness Summary",
      subtitle = "Paired sample availability across visits",
      x = NULL,
      y = "Count / Percentage"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5)
    )
  
  figures$data_completeness <- fig_completeness
  
  # --------------------------------------------------------------------------
  # 6. Create Main Composite Figure
  # --------------------------------------------------------------------------
  
  message("Creating composite cytokine figure...")
  
  # Layout design for main figure (2x3 grid)
  # Top row: Sample distribution, Detection rates, Concentrations
  # Bottom row: Model effects, Longitudinal profiles, Data completeness
  
  top_row <- plot_grid(
    fig_sample_dist,
    fig_detection,
    fig_concentrations,
    nrow = 1,
    rel_widths = c(1.2, 1, 1),
    labels = c("A", "B", "C"),
    label_size = 14
  )
  
  bottom_row <- plot_grid(
    fig_forest,
    fig_profiles,
    fig_completeness,
    nrow = 1,
    rel_widths = c(1.2, 1.2, 0.8),
    labels = c("D", "E", "F"),
    label_size = 14
  )
  
  main_figure <- plot_grid(
    top_row,
    bottom_row,
    nrow = 2,
    rel_heights = c(1, 1.2)
  )
  
  # Save main composite figure
  ggsave(
    file.path(out_dir, "Figure4_Cytokines_Main.png"),
    main_figure,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
  
  # Save individual components
  ggsave(file.path(out_dir, "cytokine_sample_distribution.png"), fig_sample_dist, 
         width = 8, height = 5, dpi = dpi)
  ggsave(file.path(out_dir, "cytokine_detection_rates.png"), fig_detection, 
         width = 7, height = 6, dpi = dpi)
  ggsave(file.path(out_dir, "cytokine_concentrations.png"), fig_concentrations, 
         width = 6, height = 6, dpi = dpi)
  ggsave(file.path(out_dir, "cytokine_model_effects.png"), fig_forest, 
         width = 10, height = 6, dpi = dpi)
  ggsave(file.path(out_dir, "cytokine_longitudinal_profiles.png"), fig_profiles, 
         width = 10, height = 7, dpi = dpi)
  ggsave(file.path(out_dir, "cytokine_data_completeness.png"), fig_completeness, 
         width = 6, height = 4, dpi = dpi)
  
  # Save heatmap separately
  save_plot_as_pdf(fig_pval_heatmap, "cytokine_pvalue_heatmap.pdf", width = 8, height = 6)
  
  message("Cytokine figures saved to: ", out_dir)
  
  return(figures)
}

#' Create supplementary cytokine correlation analysis
#' 
#' @param cyto_data Raw cytokine data
#' @param meta Metadata
#' @param out_dir Output directory
createCytokineCorrelationAnalysis <- function(cyto_data, meta, 
                                             out_dir = file.path(fig_dir, "cytokines")) {
  
  # Prepare data for correlation analysis
  cyto_wide <- cyto_data %>%
    left_join(meta, by = "sample") %>%
    filter(skin_type %in% c("LE", "NL")) %>%
    select(sample, feature, conc, skin_type, study_period) %>%
    pivot_wider(names_from = feature, values_from = conc, values_fill = 0) %>%
    column_to_rownames("sample")
  
  # Calculate correlations for each skin type and period
  correlation_results <- list()
  
  for (st in c("LE", "NL")) {
    for (period in c("flare", "treatment")) {
      data_subset <- cyto_wide %>%
        filter(skin_type == st, study_period == period) %>%
        select(-skin_type, -study_period)
      
      if (nrow(data_subset) > 5) {  # Need minimum samples for correlation
        cor_matrix <- cor(log10(data_subset + 0.001), use = "complete.obs")
        
        # Create correlation heatmap
        fig_cor <- generate_heatmap(
          cor_matrix,
          column_title = paste("Cytokine Correlations:", st, "-", period),
          name = "Correlation",
          cluster_rows = TRUE,
          cluster_cols = TRUE,
          color_scheme = c("blue", "white", "red"),
          num_breaks = 11
        )
        
        correlation_results[[paste(st, period, sep = "_")]] <- fig_cor
        
        # Save individual correlation heatmap
        save_plot_as_pdf(
          fig_cor, 
          file.path(out_dir,"cytokine_correlation_", st, "_", period, ".pdf"),
          width = 7, height = 6
        )
      }
    }
  }
  
  return(correlation_results)
}

# Main execution --------------------------------------------------------------

# Generate main cytokine figures
cytokine_figures <- generateCytokineFigures(cyto_res, width = 14)

# Generate supplementary correlation analysis
cytokine_correlations <- createCytokineCorrelationAnalysis(cyto, meta)

# Summary message
message("Figure 4 (Cytokine Analysis) generation complete!")
message("Main figure: ", file.path(fig_dir, "cytokines/Figure4_Cytokines_Main.png"))
message("Individual components and supplementary figures saved in: ", file.path(fig_dir, "cytokines/"))