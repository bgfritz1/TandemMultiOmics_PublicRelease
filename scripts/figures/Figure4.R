#------------------------------------------------------------------------------
# FIGURE 4: CYTOKINE ANALYSIS
#------------------------------------------------------------------------------
message("Generating Figure 4: Cytokine Analysis")

# Setup -----------------------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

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
#Import a few functions
source(paste0(here::here(), "/scripts/figures/FigureFunctions.R"))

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
  # 1. PCA Analysis of Cytokine Profiles (Panel A)
  # --------------------------------------------------------------------------
  
  # Prepare data for PCA
  cyto_wide_pca <- cyto %>%
    left_join(meta, by = "sample") %>%
    filter(skin_type %in% c("LE", "NL"), !is.na(conc)) %>%
    select(sample, feature, conc, skin_type, study_period, visit, study_id, total_tlss) %>%
    # Log transform and add pseudocount
    mutate(log_conc = log10(conc + 0.001)) %>%
    select(-conc) %>%
    pivot_wider(names_from = feature, values_from = log_conc, values_fill = NA)
  
  if (nrow(cyto_wide_pca) > 10) {  # Need minimum samples for PCA
    # Prepare matrix for PCA (samples as rows, cytokines as columns)
    pca_matrix <- cyto_wide_pca %>%
      select(-sample, -skin_type, -study_period, -visit, -study_id, -total_tlss) %>%
      as.matrix()
    
    rownames(pca_matrix) <- cyto_wide_pca$sample
    
    # Run PCA
    pca_result <- prcomp(pca_matrix, center = TRUE, scale. = TRUE)
    
    # Extract variance explained
    var_explained <- summary(pca_result)$importance[2, 1:2] * 100
    
    # Create PCA plot data
    pca_data <- data.frame(
      sample = rownames(pca_result$x),
      PC1 = pca_result$x[, 1],
      PC2 = pca_result$x[, 2]
    ) %>%
      left_join(cyto_wide_pca %>% select(sample, skin_type, study_period, visit), by = "sample") %>%
      mutate(
        skin_type = factor(skin_type, levels = c("LE", "NL")),
        study_period = factor(study_period, levels = c("flare", "treatment"))
      )
      # Create PCA plot
    fig_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = skin_type, shape = study_period)) +
      geom_point(size = 3, alpha = 0.8, stroke = 1.2) +
      scale_color_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
      scale_shape_manual(values = c("flare" = 21, "treatment" = 24), 
                        labels = c("flare" = "Flare", "treatment" = "Treatment")) +
      labs(
        title = "Cytokine Profile PCA",
        subtitle = "Principal component analysis of log-transformed cytokine concentrations",
        x = paste0("PC1 (", round(var_explained[1], 1), "% variance)"),
        y = paste0("PC2 (", round(var_explained[2], 1), "% variance)"),
        color = "Skin Type",
        shape = "Study Period"
      ) +
      theme_minimal(base_size = 11) +
      theme(
        plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5),
        legend.position = "bottom",
        legend.box = "horizontal"
      ) +
      guides(
        color = guide_legend(override.aes = list(shape = 16)),
        shape = guide_legend(override.aes = list(color = "black"))
      )
    
    figures$pca_analysis <- fig_pca
  } else {
    # Fallback if insufficient data
    figures$pca_analysis <- ggplot() + 
      annotate("text", x = 0, y = 0, label = "Insufficient data for PCA", size = 6) +
      theme_void()
  }
  
  # --------------------------------------------------------------------------
  # 2. Cytokine Quality Metrics (Panel B)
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
  
  # --------------------------------------------------------------------------
  # 3. Concentration Ranges (Panel C)
  # --------------------------------------------------------------------------
  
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
      y = expression(log[10] ~ "(pg Cytokine / " * mu * "g total protein + 0.001)"),
      caption = "Error bars represent CV around the mean"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5)
    )
  
  figures$concentrations <- fig_concentrations
  
  # --------------------------------------------------------------------------
  # 4. Mixed Effects Model Results (Panel D)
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
      ),
      # Add text wrapping for long labels
      term_wrapped = ifelse(nchar(term_clean) > 15, 
                           gsub("(.{1,15})(\\s|$)", "\\1\n", term_clean),
                           term_clean),
      term_wrapped = gsub("\n$", "", term_wrapped)  # Remove trailing newline
    )
    # Forest plot of significant effects
  fig_forest <- model_summary %>%
    filter(padj < 0.05) %>%
    mutate(
      feature = reorder(feature, estimate),
      lower_ci = estimate - 1.96 * std.error,
      upper_ci = estimate + 1.96 * std.error
    ) %>%
    ggplot(aes(x = estimate, y = feature, color = term_wrapped)) +
    geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
    geom_errorbarh(aes(xmin = lower_ci, xmax = upper_ci), 
                   height = 0.2, position = position_dodge(width = 0.5)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    facet_wrap(~ term_wrapped, scales = "free_x") +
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
  
  # --------------------------------------------------------------------------
  # 5. Longitudinal Profiles (Panel E)
  # --------------------------------------------------------------------------
  
  # Get top significant cytokines based on effect sizes
  top_cytokines <- model_summary %>%
    filter(padj < 0.05) %>%
    group_by(feature) %>%
    summarize(max_effect = max(abs(estimate)), .groups = "drop") %>%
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
  
  #Individual Longituindal Profiles 
  figs_individual_profiles <- lapply(unique(cyto$feature), function(x) {

    df_cyto = cyto %>%
    filter(feature == x) %>%
    left_join(meta, by = "sample") %>%
    filter(skin_type %in% c("LE", "NL")) %>%
    mutate(
      visit = factor(visit, levels = c("01", "02", "03", "04", "05", 
                                       "06", "07", "08", "09", "10")),
      skin_type = factor(skin_type, levels = c("LE", "NL")),
      log_conc = log10(conc + 0.001)  # Add small pseudocount
    )

    out <- ggplot(df_cyto, aes(x = visit, y = log_conc, color = skin_type)) +
      geom_point(alpha = 0.3, size = 0.8, position = position_jitter(width = 0.2)) +
      geom_smooth(aes(group = skin_type), method = "loess", se = TRUE, alpha = 0.3) +
      #facet_wrap(~ feature, scales = "free_y", nrow = 2) +
      geom_vline(xintercept = 5.5, linetype = "dashed", color = "gray60", alpha = 0.7) +
      scale_color_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
      labs(
        title = x,
        x = "Visit",
        y = expression(log[10] ~ "(pg Cytokine / " * mu * "g total protein + 0.001)"),
        color = "Skin Type"
      ) +
      theme_minimal(base_size = 11) +
      theme(
        plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5),
        legend.position = "bottom",
        strip.text = element_text(size = 9, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1)
      )

    return(out)
  })

  names(figs_individual_profiles) <- unique(cyto$feature)

  figures$individual_cyto_profiles <- figs_individual_profiles

  # Longitudinal profiles - combined 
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
      y = expression(log[10] ~ "(pg Cytokine / " * mu * "g total protein + 0.001)"),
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
  # 6. Correlation with Clinical Severity (Panel F)
  # --------------------------------------------------------------------------
  
  # Prepare data for clinical correlation
  cyto_clinical <- cyto %>%
    left_join(meta, by = "sample") %>%
    filter(skin_type == "LE", !is.na(total_tlss), !is.na(conc)) %>%  # Focus on lesional skin with TLSS data
    mutate(log_conc = log10(conc + 0.001))
  
  # Calculate correlations between cytokines and TLSS
  clinical_correlations <- cyto_clinical %>%
    group_by(feature) %>%
    do({
      data <- .
      if (nrow(data) > 10 && var(data$total_tlss) > 0) {  # Need variation in TLSS
        cor_test <- cor.test(data$log_conc, data$total_tlss, method = "spearman")
        tibble(
          correlation = cor_test$estimate,
          p_value = cor_test$p.value,
          n_samples = nrow(data)
        )
      } else {
        tibble(
          correlation = NA_real_,
          p_value = NA_real_,
          n_samples = nrow(data)
        )
      }
    }) %>%
    ungroup() %>%
    filter(!is.na(correlation)) %>%
    mutate(
      padj = p.adjust(p_value, "fdr"),
      significant = padj < 0.05
    ) %>%
    arrange(desc(abs(correlation)))
  
  # Get top correlating cytokines for detailed scatter plots
  top_corr_cytokines <- clinical_correlations %>%
    filter(significant) %>%
    head(4) %>%
    pull(feature)
  
  if (length(top_corr_cytokines) > 0) {
    # Create scatter plots for top correlating cytokines
    cyto_scatter_data <- cyto_clinical %>%
      filter(feature %in% top_corr_cytokines) %>%
      left_join(clinical_correlations %>% 
                select(feature, correlation, padj), by = "feature") %>%
      mutate(
        feature_label = paste0(feature, "\nr = ", round(correlation, 2), 
                              ", FDR = ", format.pval(padj, digits = 2))
      )
    
    fig_clinical_corr <- ggplot(cyto_scatter_data, aes(x = total_tlss, y = log_conc)) +
      geom_point(alpha = 0.6, size = 1.5, color = SkinTypeCols["LE"]) +
      geom_smooth(method = "lm", se = TRUE, color = "darkred", alpha = 0.3) +
      facet_wrap(~ feature_label, scales = "free_y", nrow = 2) +
      labs(
        title = "Cytokine-Clinical Severity Correlations",
        subtitle = "Spearman correlations between cytokine levels and TLSS (lesional skin)",
        x = "Total TLSS Score",
        y = expression(log[10] ~ "(pg Cytokine / " * mu * "g total protein + 0.001)"),
        caption = "Only significant correlations shown (FDR < 0.05)"
      ) +
      theme_minimal(base_size = 11) +
      theme(
        plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5),
        strip.text = element_text(size = 9, face = "bold")
      )
  } else {
    # Fallback: show all correlations as a bar plot
    fig_clinical_corr <- clinical_correlations %>%
      head(8) %>%  # Top 8 correlations
      mutate(feature = reorder(feature, abs(correlation))) %>%
      ggplot(aes(x = feature, y = correlation, fill = significant)) +
      geom_bar(stat = "identity", alpha = 0.8) +
      coord_flip() +
      scale_fill_manual(values = c("TRUE" = "#d01816", "FALSE" = "gray70"),
                       labels = c("TRUE" = "Significant", "FALSE" = "Not Significant")) +
      labs(
        title = "Cytokine-TLSS Correlations",
        subtitle = "Spearman correlations with clinical severity",
        x = "Cytokine",
        y = "Correlation with TLSS",
        fill = "Significance"
      ) +
      theme_minimal(base_size = 11) +
      theme(
        plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5),
        legend.position = "bottom"
      )
  }
  
  figures$clinical_correlation <- fig_clinical_corr
  
  # --------------------------------------------------------------------------
  # 7. Create Main Composite Figure
  # --------------------------------------------------------------------------
  
  message("Creating composite cytokine figure...")
  
  # Layout design for main figure (2x3 grid)
  # Top row: PCA, Detection rates, Concentrations
  # Bottom row: Model effects, Longitudinal profiles, Clinical correlations

  top_row <- plot_grid(
    fig_concentrations,
    fig_detection,
    figures$pca_analysis,
    nrow = 1,
    rel_widths = c(1, 1, 1),
    labels = c("A", "B", "C"),
    label_size = 14
  )
  
  bottom_row <- plot_grid(
    fig_forest,
    fig_profiles,
    figures$clinical_correlation,
    nrow = 1,
    rel_widths = c(1.2, 1.2, 1),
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
  ggsave(file.path(out_dir, "cytokine_pca_analysis.png"), figures$pca_analysis, 
         width = 6, height = 5, dpi = dpi)
  ggsave(file.path(out_dir, "cytokine_detection_rates.png"), fig_detection, 
         width = 7, height = 6, dpi = dpi)
  ggsave(file.path(out_dir, "cytokine_concentrations.png"), fig_concentrations, 
         width = 6, height = 6, dpi = dpi)
  ggsave(file.path(out_dir, "cytokine_model_effects.png"), fig_forest, 
         width = 10, height = 6, dpi = dpi)
  ggsave(file.path(out_dir, "cytokine_longitudinal_profiles.png"), fig_profiles, 
         width = 10, height = 7, dpi = dpi)
  ggsave(file.path(out_dir, "cytokine_clinical_correlation.png"), figures$clinical_correlation, 
         width = 8, height = 6, dpi = dpi)
  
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

        #Run hclust for ordering the matrix so more correlated samples are closer
        hc <- hclust(as.dist(1 - cor_matrix))

        # Create correlation heatmap
        fig_cor <- generate_heatmap(
          cor_matrix[hc$order, hc$order],
          cor_mat = TRUE,
          column_title = paste("Cytokine Correlations:", st, "-", period),
          name = "Correlation",
          column_title_rot = 0,
          cluster_rows = FALSE,
          cluster_cols = FALSE,
          color_scheme = c("blue", "white", "red"),
          num_breaks = 11
        )

        correlation_results[[paste(st, period, sep = "_")]] <- fig_cor
        
        # Save individual correlation heatmap
        save_plot_as_pdf(
          fig_cor, 
          paste0("cytokine_correlation_", st, "_", period, ".pdf"),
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

write_rds(cytokine_figures, file.path(fig_dir, "cytokines", "cyto_figs.rds"))
write_rds(cytokine_correlations, file.path(fig_dir, "cytokines", "cyto_corr_figs.rds"))

# Summary message
message("Figure 4 (Cytokine Analysis) generation complete!")
message("Main figure: ", file.path(fig_dir, "cytokines/Figure4_Cytokines_Main.png"))
message("Individual components and supplementary figures saved in: ", file.path(fig_dir, "cytokines/"))