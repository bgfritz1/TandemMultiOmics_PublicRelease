#------------------------------------------------------------------------------
# FIGURE 5: NATURAL MOISTURIZING FACTOR (NMF) ANALYSIS
#------------------------------------------------------------------------------
message("Generating Figure 5: Natural Moisturizing Factor Analysis")

# Setup -----------------------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))
source(paste0(here::here(), "/scripts/figures/FigureFunctions.R"))
#------------------------------------------------------------------------------

# Import required data
nmf <- read_delim(file.path(tab_dir, "nmf", "nmf_preprocessed_long.csv"))
nmf_res <- read_rds(file.path(tab_dir, "nmf", "nmf_analysis_complete.rds"))
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))


# Define plotting functions ---------------------------------------------------

#' Generate comprehensive NMF analysis figures
#' 
#' @param nmf_results Results from analyzeNMF function
#' @param out_dir Output directory for figures
#' @param width Figure width in inches
#' @param height Figure height in inches
#' @param dpi Resolution for saved figures
#' 
#' @return List of ggplot objects
generateNMFFigures <- function(nmf_results, 
                               out_dir = file.path(fig_dir, "nmf"),
                               width = 12, 
                               height = 10, 
                               dpi = 300) {
  
  # Create output directory if it doesn't exist
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  # Initialize list to store figures
  figures <- list()
  
  # Define NMF component colors for consistency
  nmf_colors <- c(
    "HIS" = "#E31A1C",        # Red - Histidine
    "PCA" = "#1F78B4",        # Blue - Pyrrolidone carboxylic acid
    "transUCA" = "#33A02C",   # Green - trans-Urocanic acid
    "cisUCA" = "#FF7F00",     # Orange - cis-Urocanic acid
    "totalUCA" = "#6A3D9A",   # Purple - Total urocanic acid
    "totalNMF" = "#B15928"    # Brown - Total NMF
  )
  
  # --------------------------------------------------------------------------
  # 1. Sample Distribution Overview
  # --------------------------------------------------------------------------
  
  # Sample distribution by visit, skin type, and study period
  fig_sample_dist <- nmf_results$sample_distribution %>%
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
      title = "NMF Sample Distribution",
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
  # 2. NMF Component Quality Metrics
  # --------------------------------------------------------------------------
  
  # Detection rates by NMF component and skin type
  fig_detection <- nmf_results$nmf_quality %>%
    mutate(
      feature = factor(feature, levels = names(nmf_colors)),
      skin_type = factor(skin_type, levels = c("LE", "NL"))
    ) %>%
    ggplot(aes(x = feature, y = detection_rate_percent, fill = skin_type)) +
    geom_bar(stat = "identity", position = "dodge", alpha = 0.8) +
    geom_text(aes(label = paste0(detection_rate_percent, "%")), 
              position = position_dodge(width = 0.9), 
              vjust = -0.3, size = 3) +
    scale_fill_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
    labs(
      title = "NMF Component Detection Rates",
      subtitle = "Percentage of samples with detectable NMF levels",
      x = "NMF Component",
      y = "Detection Rate (%)",
      fill = "Skin Type",
      caption = "HIS: Histidine, PCA: Pyrrolidone carboxylic acid, UCA: Urocanic acid"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5),
      legend.position = "bottom",
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  figures$detection_rates <- fig_detection
  
  # Concentration ranges by NMF component
  fig_concentrations <- nmf_results$nmf_quality %>%
    filter(skin_type == "LE") %>%  # Show one skin type to avoid redundancy
    mutate(feature = factor(feature, levels = names(nmf_colors))) %>%
    ggplot(aes(x = feature, y = median_concentration, fill = feature)) +
    geom_bar(stat = "identity", alpha = 0.8) +
    geom_errorbar(aes(ymin = mean_concentration - (mean_concentration * coefficient_variation/100),
                      ymax = mean_concentration + (mean_concentration * coefficient_variation/100)),
                  width = 0.3, color = "black") +
    scale_fill_manual(values = nmf_colors) +
    scale_y_log10() +
    labs(
      title = "NMF Component Concentration Ranges",
      subtitle = "Median concentration with coefficient of variation (Lesional skin)",
      x = "NMF Component",
      y = "Concentration (μg/mg protein, log scale)",
      caption = "Error bars represent CV around the mean"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5),
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  figures$concentrations <- fig_concentrations
  
  # --------------------------------------------------------------------------
  # 3. Component Relationship Validation
  # --------------------------------------------------------------------------
  
  # Create a summary of component relationships
  relationship_data <- data.frame(
    Relationship = c("totalUCA = transUCA + cisUCA",
                     "PCA most abundant individual component",
                     "totalNMF highest concentration",
                     "transUCA > cisUCA ratio"),
    Expected = c("Valid mathematical relationship",
                 "~50-70% of samples",
                 "~80-90% of samples", 
                 ">1.0 under normal conditions"),
    Observed = c(
      paste0(nmf_results$component_relationships$totalUCA_relationship_valid, "/", 
             nmf_results$component_relationships$totalUCA_relationship_valid + 
             nmf_results$component_relationships$totalUCA_relationship_invalid, " valid"),
      paste0(nmf_results$component_relationships$samples_where_PCA_most_abundant, "/",
             nmf_results$component_relationships$samples_analyzed, " samples"),
      paste0(nmf_results$component_relationships$samples_where_totalNMF_highest, "/",
             nmf_results$component_relationships$samples_analyzed, " samples"),
      paste0("Median: ", nmf_results$component_relationships$median_trans_cis_ratio)
    )
  )
  
  fig_relationships <- ggplot(relationship_data, aes(x = reorder(Relationship, 1:4), y = 1)) +
    geom_tile(fill = "#F0F0F0", color = "white", size = 1) +
    geom_text(aes(label = paste0("Expected: ", Expected, "\nObserved: ", Observed)), 
              size = 3, hjust = 0.5, vjust = 0.5) +
    coord_flip() +
    labs(
      title = "NMF Component Relationship Validation",
      subtitle = "Biochemical relationships between NMF components",
      x = NULL,
      y = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5),
      axis.text.y = element_text(size = 9),
      axis.text.x = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank()
    )
  
  figures$component_relationships <- fig_relationships
  
  # --------------------------------------------------------------------------
  # 4. Mixed Effects Model Results
  # --------------------------------------------------------------------------
  
  # Prepare model results for visualization
  model_summary <- nmf_results$model_results %>%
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
  if (nrow(model_summary %>% filter(padj < 0.05)) > 0) {
    fig_forest <- model_summary %>%
      filter(padj < 0.05) %>%
      mutate(
        feature = factor(feature, levels = names(nmf_colors)),
        lower_ci = estimate - 1.96 * std.error,
        upper_ci = estimate + 1.96 * std.error
      ) %>%
      ggplot(aes(x = estimate, y = feature, color = feature)) +
      geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
      geom_errorbarh(aes(xmin = lower_ci, xmax = upper_ci), 
                     height = 0.2, position = position_dodge(width = 0.5)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
      facet_wrap(~ term_clean, scales = "free_x") +
      scale_color_manual(values = nmf_colors) +
      labs(
        title = "Significant NMF Model Effects",
        subtitle = "Fixed effects estimates with 95% confidence intervals (FDR < 0.05)",
        x = "Effect Size (log scale)",
        y = "NMF Component",
        color = "Component"
      ) +
      theme_minimal(base_size = 11) +
      theme(
        plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5),
        legend.position = "none",
        strip.text = element_text(size = 9, face = "bold")
      )
  } else {
    # Create placeholder if no significant effects
    fig_forest <- ggplot() +
      geom_text(aes(x = 0.5, y = 0.5), label = "No significant effects\n(FDR < 0.05)", 
                size = 6, hjust = 0.5, vjust = 0.5) +
      labs(title = "NMF Model Effects", subtitle = "No significant fixed effects found") +
      theme_minimal() +
      theme(
        plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank()
      )
  }
  
  figures$model_effects <- fig_forest
  
  # Heatmap of p-values for all effects
  if (nrow(model_summary) > 0) {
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
  }
  
  # --------------------------------------------------------------------------
  # 5. Longitudinal Profiles of NMF Components
  # --------------------------------------------------------------------------
  
  # Prepare data for longitudinal plotting
  nmf_long <- nmf %>%
    left_join(meta, by = "sample") %>%
    filter(skin_type %in% c("LE", "NL")) %>%
    mutate(
      visit = factor(visit, levels = c("01", "02", "03", "04", "05", 
                                       "06", "07", "08", "09", "10")),
      skin_type = factor(skin_type, levels = c("LE", "NL")),
      feature = factor(feature, levels = names(nmf_colors)),
      log_conc = log10(conc_corrected + 0.001)  # Add small pseudocount
    )
  
  # Longitudinal profiles for all components
  fig_profiles <- ggplot(nmf_long, aes(x = visit, y = log_conc, color = skin_type)) +
    geom_point(alpha = 0.3, size = 0.8, position = position_jitter(width = 0.2)) +
    geom_smooth(aes(group = skin_type), method = "loess", se = TRUE, alpha = 0.3, span = 0.8) +
    facet_wrap(~ feature, scales = "free_y", nrow = 2) +
    geom_vline(xintercept = 5.5, linetype = "dashed", color = "gray60", alpha = 0.7) +
    scale_color_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
    labs(
      title = "Longitudinal NMF Component Profiles",
      subtitle = "Natural moisturizing factors over time by skin type",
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
  # 6. Patient Completeness Overview
  # --------------------------------------------------------------------------
  
  # Simple summary of data completeness
  completeness_summary <- data.frame(
    Metric = c("Patients with any paired visits", 
               "Patients with all paired visits",
               "Mean paired visits per patient",
               "Overall visit pairing rate (%)"),
    Value = c(
      nmf_results$patient_completeness$patients_with_any_paired_visits,
      nmf_results$patient_completeness$patients_with_all_paired_visits,
      nmf_results$patient_completeness$mean_paired_visits_per_patient,
      nmf_results$patient_completeness$overall_visit_pairing_rate
    )
  )
  
  fig_completeness <- ggplot(completeness_summary, aes(x = reorder(Metric, Value), y = Value)) +
    geom_bar(stat = "identity", fill = "#B15928", alpha = 0.8) +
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
  # 7. Create Main Composite Figure
  # --------------------------------------------------------------------------
  
  message("Creating composite NMF figure...")
  
  # Layout design for main figure (2x3 grid)
  # Top row: Sample distribution, Detection rates, Component relationships
  # Bottom row: Model effects, Longitudinal profiles, Data completeness
  
  top_row <- plot_grid(
    fig_sample_dist,
    fig_detection,
    fig_relationships,
    nrow = 1,
    rel_widths = c(1.2, 1, 1.1),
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
    file.path(out_dir, "Figure5_NMF_Main.png"),
    main_figure,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
  
  # Save individual components
  ggsave(file.path(out_dir, "nmf_sample_distribution.png"), fig_sample_dist, 
         width = 8, height = 5, dpi = dpi)
  ggsave(file.path(out_dir, "nmf_detection_rates.png"), fig_detection, 
         width = 7, height = 6, dpi = dpi)
  ggsave(file.path(out_dir, "nmf_concentrations.png"), fig_concentrations, 
         width = 7, height = 6, dpi = dpi)
  ggsave(file.path(out_dir, "nmf_component_relationships.png"), fig_relationships, 
         width = 8, height = 5, dpi = dpi)
  ggsave(file.path(out_dir, "nmf_model_effects.png"), fig_forest, 
         width = 10, height = 6, dpi = dpi)
  ggsave(file.path(out_dir, "nmf_longitudinal_profiles.png"), fig_profiles, 
         width = 10, height = 7, dpi = dpi)
  ggsave(file.path(out_dir, "nmf_data_completeness.png"), fig_completeness, 
         width = 6, height = 4, dpi = dpi)
  
  # Save heatmap separately if it exists
  if (exists("fig_pval_heatmap")) {
    save_plot_as_pdf(fig_pval_heatmap, "nmf_pvalue_heatmap.pdf", width = 8, height = 6)
  }
  
  message("NMF figures saved to: ", out_dir)
  
  return(figures)
}

#' Create supplementary NMF correlation and trend analysis
#' 
#' @param nmf_data Raw NMF data
#' @param meta Metadata
#' @param out_dir Output directory
createNMFSupplementaryAnalysis <- function(nmf_data, meta, 
                                          out_dir = file.path(fig_dir, "nmf")) {
  
  # Prepare data for correlation analysis
  nmf_wide <- nmf_data %>%
    left_join(meta, by = "sample") %>%
    filter(skin_type %in% c("LE", "NL")) %>%
    select(sample, feature, conc_corrected, skin_type, study_period) %>%
    pivot_wider(names_from = feature, values_from = conc_corrected, values_fill = 0) %>%
    column_to_rownames("sample")
  
  # Calculate correlations for each skin type and period
  correlation_results <- list()
  
  for (st in c("LE", "NL")) {
    for (period in c("flare", "treatment")) {
      data_subset <- nmf_wide %>%
        filter(skin_type == st, study_period == period) %>%
        select(-skin_type, -study_period)
      
      if (nrow(data_subset) > 5) {  # Need minimum samples for correlation
        cor_matrix <- cor(log10(data_subset + 0.001), use = "complete.obs")
        
        # Create correlation heatmap
        fig_cor <- generate_heatmap(
          cor_matrix,
          column_title = paste("NMF Correlations:", st, "-", period),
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
          paste0("nmf_correlation_", st, "_", period, ".pdf"),
          width = 7, height = 6
        )
      }
    }
  }
  
  # Create trans/cis UCA ratio analysis
  ratio_data <- nmf_wide %>%
    filter(!is.na(transUCA), !is.na(cisUCA), cisUCA > 0) %>%
    mutate(trans_cis_ratio = transUCA / cisUCA) %>%
    rownames_to_column("sample") %>%
    #left_join(meta, by = "sample") %>%
    filter(skin_type %in% c("LE", "NL"))
  
  if (nrow(ratio_data) > 10) {
    fig_ratio <- ggplot(ratio_data, aes(x = skin_type, y = trans_cis_ratio, fill = skin_type)) +
      geom_boxplot(alpha = 0.7) +
      geom_jitter(width = 0.2, alpha = 0.5) +
      scale_fill_manual(values = SkinTypeCols) +
      scale_y_log10() +
      labs(
        title = "trans/cis Urocanic Acid Ratio",
        subtitle = "Ratio indicative of UV exposure and skin barrier function",
        x = "Skin Type",
        y = "trans-UCA / cis-UCA Ratio (log scale)",
        caption = "Higher ratios indicate less UV-induced isomerization"
      ) +
      theme_minimal() +
      theme(legend.position = "none")
    
    ggsave(file.path(out_dir, "nmf_trans_cis_ratio.png"), fig_ratio, 
           width = 6, height = 5, dpi = 300)
    
    correlation_results$trans_cis_ratio <- fig_ratio
  }
  
  return(correlation_results)
}

# Main execution --------------------------------------------------------------

# Generate main NMF figures
nmf_figures <- generateNMFFigures(nmf_res, width = 14)

# Generate supplementary analysis
nmf_supplementary <- createNMFSupplementaryAnalysis(nmf, meta)

# Summary message
message("Figure 5 (NMF Analysis) generation complete!")
message("Main figure: ", file.path(fig_dir, "nmf/Figure5_NMF_Main.png"))
message("Individual components and supplementary figures saved in: ", file.path(fig_dir, "nmf/"))