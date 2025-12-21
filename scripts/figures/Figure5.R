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
  # 1. Flare vs Treatment Period NMF Dynamics (Panel A)
  # --------------------------------------------------------------------------
  
  # Prepare data for period-specific analysis
  nmf_long <- nmf %>%
    dplyr::left_join(meta, by = "sample") %>%
    dplyr::filter(skin_type %in% c("LE", "NL", "SK")) %>% 
    dplyr::mutate(
      visit = factor(visit, levels = c("01", "02", "03", "04", "05", 
                                       "06", "07", "08", "09", "10")),
      skin_type = factor(skin_type, levels = c("LE", "NL", "SK")), 
      feature = factor(feature, levels = names(nmf_colors)),
      conc_for_log = ifelse(conc_corrected > 0 & !is.na(conc_corrected), conc_corrected, NA_real_),
      log_conc = log(conc_for_log), # Natural log; NA for non-positive or NA conc_corrected
      visit_numeric = as.numeric(as.character(visit))
    )
  
  # Calculate slopes for flare and treatment periods -- THIS ENTIRE BLOCK IS REPLACED
  # period_slopes <- nmf_long %>%
  #   dplyr::filter(!is.na(conc_corrected) & below_LOD == FALSE) %>%
  #   dplyr::group_by(study_id, skin_type, feature) %>%
  #   dplyr::do({
  #     data <- .
  #       # Flare period slope (visits 1-5)
  #     flare_data <- data %>% dplyr::filter(visit_numeric <= 5, !is.na(log_conc))
  #     flare_slope <- if(nrow(flare_data) >= 3) {
  #       stats::coef(stats::lm(log_conc ~ visit_numeric, data = flare_data))[2]
  #     } else { NA_real_ }
  #     
  #     # Treatment period slope (visits 6-10)
  #     treat_data <- data %>% dplyr::filter(visit_numeric >= 6, !is.na(log_conc))
  #     treat_slope <- if(nrow(treat_data) >= 3) {
  #       stats::coef(stats::lm(log_conc ~ visit_numeric, data = treat_data))[2]
  #     } else { NA_real_ }
  #     
  #     tibble::tibble(
  #       flare_slope = flare_slope,
  #       treatment_slope = treat_slope
  #     )
  #   }) %>%
  #   dplyr::ungroup()
  
  # Create the flare vs treatment dynamics plot -- THIS ENTIRE GGPLOT BLOCK IS REPLACED
  # fig_flare_treatment_dynamics <- period_slopes %>%
  #   dplyr::filter(!is.na(flare_slope), !is.na(treatment_slope)) %>%
  #   tidyr::pivot_longer(cols = c(flare_slope, treatment_slope), 
  #                names_to = "period", values_to = "slope") %>%
  #   dplyr::mutate(
  #     period = factor(dplyr::case_when(
  #       period == "flare_slope" ~ "Flare Period\\n(Visits 1-5)",
  #       period == "treatment_slope" ~ "Treatment Period\\n(Visits 6-10)"
  #     ), levels = c("Flare Period\\n(Visits 1-5)", "Treatment Period\\n(Visits 6-10)"))
  #   ) %>%
  #   ggplot2::ggplot(ggplot2::aes(x = period, y = slope, fill = skin_type)) +
  #   ggplot2::geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  #   ggplot2::geom_jitter(width = 0.3, alpha = 0.5, size = 0.8) +
  #   ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  #   ggplot2::facet_wrap(~ feature, scales = "free_y", nrow = 2) +
  #   ggplot2::scale_fill_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
  #   ggplot2::labs(
  #     title = "NMF Dynamics: Flare vs Treatment Periods",
  #     subtitle = "Rate of change (slope) in NMF levels during disease progression and recovery",
  #     x = "Study Period",
  #     y = "Rate of Change (ln concentration/visit)",
  #     fill = "Skin Type",
  #     caption = "Positive slopes indicate increasing NMF levels; negative slopes indicate decreasing levels"
  #   ) +
  #   ggplot2::theme_minimal(base_size = 11) +
  #   ggplot2::theme(
  #     plot.title = ggplot2::element_text(size = 13, face = "bold", hjust = 0.5),
  #     plot.subtitle = ggplot2::element_text(size = 10, hjust = 0.5),
  #     legend.position = "bottom",
  #     strip.text = ggplot2::element_text(size = 9, face = "bold"),
  #     axis.text.x = ggplot2::element_text(size = 9)
  #   )

  # --- NEW PANEL A: Stacked Bar Plot of NMF Concentrations ---
  nmf_features_for_panel_a <- c("HIS", "PCA", "transUCA", "cisUCA")

  plot_data_panel_a_stacked <- nmf_long %>%
    dplyr::filter(feature %in% nmf_features_for_panel_a) %>%
    dplyr::mutate(
      study_period_label = factor(dplyr::case_when(
        visit_numeric <= 5 ~ "Flare Period\\n(Visits 1-5)",
        visit_numeric >= 6 ~ "Treatment Period\\n(Visits 6-10)",
        TRUE ~ NA_character_ 
      ), levels = c("Flare Period\\n(Visits 1-5)", "Treatment Period\\n(Visits 6-10)"))
    ) %>%
    dplyr::filter(!is.na(study_period_label) & !is.na(conc_corrected) & 
           !is.na(skin_type) & !is.na(feature)) %>%
    dplyr::group_by(skin_type, study_period_label, feature) %>%
    dplyr::summarise(mean_conc = mean(conc_corrected, na.rm = TRUE), .groups = 'drop') %>%
    dplyr::mutate(feature = factor(feature, levels = nmf_features_for_panel_a))

  fig_flare_treatment_dynamics <- ggplot2::ggplot(plot_data_panel_a_stacked,
                                         ggplot2::aes(x = skin_type, y = mean_conc, fill = feature)) +
    ggplot2::geom_col(position = "stack", alpha = 0.8, width = 0.7) + 
    ggplot2::facet_wrap(~ study_period_label, scales = "free_y") + 
    ggplot2::scale_fill_manual(
      values = nmf_colors, 
      name = "NMF Component"
    ) +
    ggplot2::labs(
      title = "NMF Component Mean Concentrations",
      subtitle = "HIS, PCA, transUCA, and cisUCA by skin type and study period",
      x = "Skin Type",
      y = "Mean Concentration", 
      caption = "Bars show mean concentrations. 'Control' skin type included."
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = ggplot2::rel(1.15), face = "bold", hjust = 0.5, margin = ggplot2::margin(b = 3)),
      plot.subtitle = ggplot2::element_text(size = ggplot2::rel(0.95), hjust = 0.5, margin = ggplot2::margin(b = 8)),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(size = ggplot2::rel(0.9), face = "bold"),
      legend.text = ggplot2::element_text(size = ggplot2::rel(0.85)),
      strip.text = ggplot2::element_text(size = ggplot2::rel(0.95), face = "bold", margin = ggplot2::margin(t = 4, b = 4)),
      axis.title.x = ggplot2::element_text(size = ggplot2::rel(1.0), face = "bold", margin = ggplot2::margin(t = 8)),
      axis.title.y = ggplot2::element_text(size = ggplot2::rel(1.0), face = "bold", margin = ggplot2::margin(r = 8)),
      axis.text.x = ggplot2::element_text(size = ggplot2::rel(0.9), hjust = 0.5), 
      axis.text.y = ggplot2::element_text(size = ggplot2::rel(0.9)),
      panel.spacing = grid::unit(1, "lines") # Added grid:: for unit
    )
  # --- END OF NEW PANEL A ---
  
  figures$flare_treatment_dynamics <- fig_flare_treatment_dynamics
  
  # --------------------------------------------------------------------------
  # 2. NMF Component Quality Metrics (Panel B)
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
  
  # --------------------------------------------------------------------------
  # 3. Component Relationship Validation (Panel C)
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
  # 4. Mixed Effects Model Results (Panel D)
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
    
    # Prepare data for the forest plot
    plot_data_main <- model_summary %>%
      filter(padj < 0.05) %>%
      mutate(
        feature = factor(feature, levels = names(nmf_colors)),
        lower_ci = estimate - 1.96 * std.error,
        upper_ci = estimate + 1.96 * std.error
      )

    # Data for expanding limits symmetrically per facet
    # This ensures that if plot_data_main is empty, limit_expansion_data is also empty with correct structure
    if (nrow(plot_data_main) > 0) {
      limit_expansion_data <- plot_data_main %>%
        group_by(term_clean) %>%
        summarise(
          # Calculate the range of data for x-axis within this group
          min_x_val = min(lower_ci, na.rm = TRUE),
          max_x_val = max(upper_ci, na.rm = TRUE),
          .groups = 'drop'
        ) %>%
        # Determine the largest absolute value to make limits symmetric around 0
        mutate(
          # pmax propagates NA if any input is NA. abs(Inf) is Inf.
          symmetric_bound = pmax(abs(min_x_val), abs(max_x_val), na.rm = FALSE) 
        ) %>%
        # Filter out groups where symmetric_bound could not be calculated (e.g., all NA/Inf CIs)
        filter(!is.na(symmetric_bound) & is.finite(symmetric_bound)) %>%
        # Create two rows for each term_clean: one for -symmetric_bound, one for +symmetric_bound
        reframe(
          # term_clean is implicitly carried over by reframe from the grouping
          feature = factor(names(nmf_colors)[1], levels = names(nmf_colors)), # Dummy feature for y-aesthetic
          x_for_blank = c(-symmetric_bound, symmetric_bound)
        )
    } else {
      limit_expansion_data <- tibble(
        term_clean = character(), 
        feature = factor(levels = names(nmf_colors)), 
        x_for_blank = numeric()
      )
    }

    fig_forest <- ggplot(plot_data_main, aes(x = estimate, y = feature, color = feature)) +
      # Add geom_blank to enforce symmetric limits per facet, only if limit_expansion_data has rows
      { if (nrow(limit_expansion_data) > 0) geom_blank(data = limit_expansion_data, aes(x = x_for_blank, y = feature)) } +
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
  
  # --------------------------------------------------------------------------
  # 5. Longitudinal Profiles of NMF Components (Panel E)
  # --------------------------------------------------------------------------
  
  # Filter data for plotting
  nmf_plot_data <- nmf_long %>% 
    filter(!is.na(log_conc) & below_LOD == FALSE)

  # Get data for paired t-tests
  totalnmf_stats <- read_delim(file.path(tab_dir, "nmf", "nmf_skin_type_comparisons.csv"))

  # Calculate mean and SD for control group (SK) across all visits
  control_stats <- nmf_plot_data %>%
    filter(feature == "totalNMF", skin_type == "SK") %>%
    summarize(
      mean_log_conc = mean(log_conc, na.rm = TRUE),
      sd_log_conc = sd(log_conc, na.rm = TRUE)
    )

  # Set up annotation for totalNMF plot
  df_total_tlss_annot <- nmf_plot_data %>% 
    filter(feature == "totalNMF") %>% 
    group_by(visit, feature) %>% 
    summarize(y_pos = max(log_conc, na.rm = TRUE) + 0.2) %>% 
    left_join(totalnmf_stats, by = c("visit", "feature")) %>% 
    mutate(
      signif = case_when(
        padj < 0.001 ~ "***",
        padj < 0.01 ~ "**",
        padj < 0.05 ~ "*",
        TRUE ~ ""
    )
  )
  
  # Create total TLSS plot (top)
 fig_total_tlss <- nmf_plot_data %>%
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
    data = df_total_tlss_annot,
    aes(x = factor(visit), y = y_pos, label = signif),
    inherit.aes = FALSE,
    size = 7
  ) +
  labs(
    title = "Natural Moisturizing Factor (NMF)",
    x = "Study Visit",
    y = expression(paste("ln(nmol/ ", mu, "g protein)")),
    color = "Skin Type", 
    caption = "Dashed line represents mean of the control (non-AD) group"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(size = 11, face = "bold", hjust = 0.5, margin = margin(b = 15)),
    axis.title = element_text(size = 11, face = "bold"),
    axis.text = element_text(size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = c(0.9,0.3),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90"),
    plot.margin = margin(t = 10, r = 20, b = 10, l = 20)
  )
    
  # Create individual component plots
  individual_components <- c("PCA", "HIS", "transUCA", "cisUCA", "totalUCA")
  component_plots <- list()
  
  for(comp in individual_components) {
    control_stats <- nmf_plot_data %>%
    filter(feature == "totalNMF", skin_type == "SK", feature == comp) %>%
    summarize(
      mean_log_conc = mean(log_conc, na.rm = TRUE),
      sd_log_conc = sd(log_conc, na.rm = TRUE)
    )

    component_plots[[comp]] <- nmf_plot_data %>%
      filter(feature == comp) %>%
      ggplot(aes(x = visit, y = log_conc, color = skin_type)) +
      geom_hline(yintercept = control_stats$mean_log_conc, linetype = "dashed", color = "black", size = 1.2) +
      geom_vline(xintercept = 5.5, linetype = "dashed", color = "gray80", alpha = 0.7) +
      geom_point(alpha = 0.4, size = 1.2, position = position_jitter(width = 0.2, seed = 123)) +
      geom_smooth(aes(group = skin_type), method = "loess", se = TRUE, alpha = 0.2, span = 0.8, linewidth = 1) +
      scale_color_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
      scale_x_discrete(expand = expansion(add = 0.5)) +
      ylim(-7, 0.3) +
      labs(
        title = comp,
        x = "Study Visit",
        y = expression(paste("Normalized concentration ln(nmol/ ", mu, "g protein)"))
      ) +
      theme_minimal(base_size = 9) +
      theme(
        plot.title = element_text(size = 13, face = "bold", hjust = 0.5, margin = margin(b = 10)),
        axis.title = element_text(size = 12, face = "bold"),
        axis.text = element_text(size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none",
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90"),
        plot.margin = margin(t = 5, r = 15, b = 5, l = 15)
      )
  }
  
  lay <- rbind(
    c(1,1,1),
    c(2,3,4)
  )

  #Default margins
  margin <- theme(plot.margin = unit(c(0.3, 0.3, 0.3, 0.3), "cm"))

  #define the plots 
  g <- list(
    fig_total_tlss, 
    component_plots[["PCA"]],
    component_plots[["HIS"]] + 
      theme(axis.text.y = element_blank(), 
            axis.title.y = element_blank()),
    component_plots[["totalUCA"]] + 
      theme(axis.text.y = element_blank(), 
            axis.title.y = element_blank())#,        
    # component_plots[["transUCA"]] + 
      # theme(axis.text.y = element_blank(), 
            # axis.title.y = element_blank()),
    # component_plots[["cisUCA"]] + 
      # theme(axis.text.y = element_blank(), 
            # axis.title.y = element_blank()))
  )

  p.final <- arrangeGrob(grobs = lapply(g, "+", margin), layout_matrix = lay)

  fig_profiles <- as_ggplot(p.final) 

  figures$longitudinal_profiles <- fig_profiles
  
  # --------------------------------------------------------------------------
  # 6. Trans/cis UCA Ratio Evolution (Panel F)
  # --------------------------------------------------------------------------
  
  # Calculate trans/cis UCA ratio over time
  ratio_data <- nmf_long %>%
    filter(feature %in% c("transUCA", "cisUCA")) %>%
    select(sample, study_id, visit, skin_type, study_period, feature, conc_corrected) %>%
    pivot_wider(names_from = feature, values_from = conc_corrected) %>%
    filter(!is.na(transUCA), !is.na(cisUCA)) %>% # Keep NA rows for now, handle ratio later
    mutate(
      trans_cis_ratio = ifelse(cisUCA > 0, transUCA / cisUCA, NA_real_), # Avoid division by zero, result NA if cisUCA is not positive
      log_ratio = ifelse(trans_cis_ratio > 0 & !is.na(trans_cis_ratio), log(trans_cis_ratio), NA_real_) # Natural log; NA for non-positive or NA ratios
    )
  
  # Create the trans/cis ratio evolution plot
  # Filter out NA log_ratio values before plotting if geom_smooth has issues, though it should handle NAs by default
  fig_trans_cis_ratio <- ratio_data %>%
    filter(!is.na(log_ratio)) %>% # Explicitly remove NA log_ratios before plotting
    ggplot(aes(x = visit, y = log_ratio, color = skin_type)) +
    geom_point(alpha = 0.4, size = 1, position = position_jitter(width = 0.2)) +
    geom_smooth(aes(group = skin_type), method = "loess", se = TRUE, alpha = 0.3, span = 0.8) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "gray50", alpha = 0.8) +
    geom_vline(xintercept = 5.5, linetype = "dashed", color = "gray60", alpha = 0.7) +
    scale_color_manual(values = SkinTypeCols, labels = SkinTypeLabels) +
    labs(
      title = "trans/cis Urocanic Acid Ratio Evolution",
      subtitle = "Functional barrier marker over time (higher ratios indicate better barrier function)",
      x = "Visit",
      y = "ln(trans-UCA / cis-UCA Ratio)",
      color = "Skin Type",
      caption = "Ratio >1 (log ratio >0) indicates predominantly trans-UCA, suggesting intact barrier function"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5),
      legend.position = "bottom",
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  # Add summary statistics annotation
  ratio_summary <- ratio_data %>%
    group_by(skin_type) %>%
    summarize(
      median_ratio = median(trans_cis_ratio, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Add text annotation to the plot
  fig_trans_cis_ratio <- fig_trans_cis_ratio +
    annotate("text", x = 2, y = max(ratio_data$log_ratio, na.rm = TRUE) * 0.9, 
             label = paste0("Median ratios:\nLE: ", round(ratio_summary$median_ratio[1], 2),
                           "\nNL: ", round(ratio_summary$median_ratio[2], 2)),
             size = 3, hjust = 0, vjust = 1, color = "gray30")
  
  figures$trans_cis_ratio <- fig_trans_cis_ratio

  # --------------------------------------------------------------------------
  # XX. NMF Relative Abundance 
  # --------------------------------------------------------------------------
  
  fig_nmf_relabund <-  read_delim(file.path(tab_dir, "nmf", "nmf_rel_abund.csv")) %>% 
    left_join(meta, by = "sample") %>%
    ggplot(aes(x = visit, y = rel_abund, group = interaction(feature, study_id), color = feature, fill = feature)) +
    geom_line(size = 1.8, alpha = 0.05) +
    geom_point(size = 2.5, alpha = 0.05, shape = 21, stroke = 0.5) +
    geom_smooth(aes(group = feature))+
    facet_wrap(~ skin_type, nrow = 1, labeller = label_both) +
    # scale_color_manual(values = nmf_colors, name = "NMF Component") +
    # scale_fill_manual(values = nmf_colors, name = "NMF Component") +
    labs(
      title = "Mean Relative Abundance of NMF Components Over Visits",
      subtitle = "Longitudinal trends for HIS, PCA, transUCA, and cisUCA by skin type",
      x = "Visit",
      y = "Mean Relative Abundance",
      color = "NMF Component",
      fill = "NMF Component",
      caption = "Shaded ribbons show ±1 SE. Each panel: skin type."
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(b = 6)),
      plot.subtitle = element_text(size = 13, hjust = 0.5, margin = margin(b = 10)),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = 12),
      legend.text = element_text(size = 11),
      axis.title.x = element_text(face = "bold", size = 13, margin = margin(t = 8)),
      axis.title.y = element_text(face = "bold", size = 13, margin = margin(r = 8)),
      axis.text.x = element_text(size = 12, angle = 0, hjust = 0.5),
      axis.text.y = element_text(size = 12),
      strip.text = element_text(face = "bold", size = 13, margin = margin(t = 6, b = 6)),
      panel.spacing = grid::unit(1.2, "lines")
    )

  # Save publication-quality figure
  ggsave(file.path(out_dir, "nmf_relative_abundance.png"), fig_nmf_relabund, width = 12, height = 6, dpi = dpi, bg = "white")

  figures$nmf_relative_abundance <- fig_nmf_relabund

  # --------------------------------------------------------------------------
  # 7. Create Main Composite Figure
  # --------------------------------------------------------------------------
  
  message("Creating composite NMF figure...")
  
  # Layout design for main figure (2x3 grid)
  # Top row: Flare vs Treatment dynamics, Detection rates, Component relationships
  # Bottom row: Model effects, Longitudinal profiles, Trans/cis ratio evolution
  
  top_row <- plot_grid(
    fig_flare_treatment_dynamics,
    fig_detection,
    fig_relationships,
    nrow = 1,
    rel_widths = c(1.3, 1, 1.1),
    labels = c("A", "B", "C"),
    label_size = 14
  )
  
  bottom_row <- plot_grid(
    fig_forest,
    fig_profiles,
    fig_trans_cis_ratio,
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
    file.path(out_dir, "Figure5_NMF_Main.png"),
    main_figure,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )

  #Save RDS list with NMF figures 
  write_rds(
    x = list(
      "fig_flare_treatment_dynamics" = fig_flare_treatment_dynamics,
      "fig_detection" = fig_detection,
      "fig_relationships" = fig_relationships,
      "fig_forest" = fig_forest,
      "fig_profiles" = fig_profiles,
      "fig_total_nmf" = fig_total_tlss,
      "fig_trans_cis_ratio" = fig_trans_cis_ratio), 
    file = file.path(out_dir, "all_nmf_figures.rds")
  )
  
  # Save individual components
  ggsave(file.path(out_dir, "nmf_flare_treatment_dynamics.png"), fig_flare_treatment_dynamics, 
         width = 8, height = 6, dpi = dpi)
  ggsave(file.path(out_dir, "nmf_detection_rates.png"), fig_detection, 
         width = 7, height = 6, dpi = dpi)
  ggsave(file.path(out_dir, "nmf_component_relationships.png"), fig_relationships, 
         width = 8, height = 5, dpi = dpi)
  ggsave(file.path(out_dir, "nmf_model_effects.png"), fig_forest, 
         width = 10, height = 6, dpi = dpi)
  ggsave(file.path(out_dir, "nmf_longitudinal_profiles.png"), fig_profiles, 
         width = 10, height = 7, dpi = dpi)
  ggsave(file.path(out_dir, "nmf_trans_cis_ratio.png"), fig_trans_cis_ratio, 
         width = 8, height = 6, dpi = dpi)
  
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