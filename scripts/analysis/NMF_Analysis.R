#------------------------------------------------------------------------------
# Analysis of NMF Data
#
#
# Setup -----------------------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))
#------------------------------------------------------------------------------

#Functions: 

importNMF <- function(nmf_path) {
  #Import NMF data
  nmf <- read_delim(nmf_path)

  #Pivot longer 
  nmf_long <- nmf %>% 
    select(Study_ID, contains("_corrected")) %>% 
    pivot_longer(!Study_ID, names_to = "feature", values_to = "conc_corrected") %>%
    mutate(
      feature = gsub("_corrected", "", feature), 
      Study_ID = standardizeNames(Study_ID, "nmf"), 
      conc_corrected = ifelse(conc_corrected == "**", NA, conc_corrected), 
      conc_corrected = as.numeric(conc_corrected)
      ) %>%
    rename(sample = Study_ID)

  # Impute 0 values with min_positive/2 for each feature
  nmf_long <- nmf_long %>%
    group_by(feature) %>%
    mutate(
      # Calculate min positive concentration for the current feature, ignoring NAs.
      # If all non-NA values are 0 or less, min_positive_conc will be Inf.
      min_positive_conc = min(conc_corrected[conc_corrected > 0 & !is.na(conc_corrected)], na.rm = TRUE),
      below_LOD = ifelse(conc_corrected < min_positive_conc, TRUE, FALSE),
    ) %>%
    # Perform imputation for 0 values only if a finite positive minimum was found.
    # Otherwise, original values (including 0s if no positive min was found) are kept.
    mutate(
      conc_corrected = ifelse(conc_corrected == 0 & is.finite(min_positive_conc), 
                              min_positive_conc / 2, 
                              conc_corrected), 
    ) %>%
    ungroup() %>%
    select(-min_positive_conc) # Remove the temporary helper column
  
  return(nmf_long)
}

preprocessNMF <- function(nmf_data, remove_outliers, id_colname,
                               excl_samples=NULL,
                               outlier_pcs= 2, 
                               outlier_sd_thresh=6, 
                               out_dir = NULL) {
  df_nmf<- nmf_data
  
  #Remove if specified in excl_list
  if (length(excl_samples) > 0) {
    df_nmf <- cyto_data %>% filter(!sample %in% excl_samples)
    removed_samples <- setdiff(cyto_data$sample, df_nmf$sample)
    message(paste0("Removed samples (in exclude list): ", removed_samples))
  } 

  # Remove measurements with missing values 
  if (!nrow(df_nmf) == nrow(na.omit(df_nmf))) {
  message(paste0("Removing ", nrow(df_nmf) - nrow(na.omit(df_nmf)), " measurements with NA values"))
  df_nmf <- na.omit(df_nmf)
  } 

  if(remove_outliers){
    df_scale <- df_nmf %>% 
      pivot_wider(id_cols = "sample", names_from = "feature", values_from = "conc_corrected") %>% 
      mutate(across(!sample, as.numeric))


    # Step 3: Scale the df
    scaled_df <- 
      #transpose so cols = samples and rows = nmf proteins
      df_scale %>% 
      column_to_rownames(id_colname) %>% 
      scale() %>%   #scale and transpose back
      na.omit()
    
    # Step 4: Run PCA on samples
    pca_res <- prcomp(scaled_df)
    
    # Step 5: Identify samples more than 6 SDs away from the mean on any given principal component column
    outliers <- apply(pca_res$x[,1:outlier_pcs], 2, function(x) { 
      which(abs(x - mean(x)) > (outlier_sd_thresh * sd(x))) 
    })
    
    if (length(outliers) > 0) {
      #Filter outliers if necessary
      outliers <- names(unlist(outliers))
      message(paste0("Identified Outliers with PCA: ", outliers, "\n"))
      outliers <- gsub("PC[0-9]+/.", "", outliers)
      df_nmf <- df_nmf %>% filter(!(sample %in% outliers))

    } else{
      message("No nmf outliers identified with PCA..continuing")
      df_nmf
    }

  }
      # Export Results 
  if (!is.null(out_dir)) {
    if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
    # Export long, preprocessed data
    write_delim(df_nmf, file.path(out_dir, "nmf_preprocessed_long.csv"))
  }

  return(df_nmf)
}

#' Comprehensive Analysis of Natural Moisturizing Factor (NMF) Data
#' 
#' This function performs a comprehensive analysis of NMF data including:
#' - Dataset characterization and quality metrics
#' - Longitudinal trends analysis using mixed effects models
#' - Differences between skin types, visits, and study periods
#' - Sample completeness and distribution assessment
#' 
#' @param nmf_data Long-format NMF data with columns: sample, feature, conc_corrected
#' @param meta Sample metadata with study_id, visit, skin_type, study_period, etc.
#' @param out_dir Output directory to save results (optional)
#' @return List containing analysis results and statistical models
#' 
#' @details
#' NMF components analyzed:
#' - HIS: Histidine (precursor for urocanic acid)
#' - PCA: Pyrrolidone carboxylic acid (major NMF component, humectant)
#' - transUCA: trans-Urocanic acid (predominant form, UV absorber)
#' - cisUCA: cis-Urocanic acid (formed upon UV exposure, immunosuppressive)
#' - totalUCA: Total urocanic acid (sum of cis and trans forms)  
#' - totalNMF: Total natural moisturizing factors
#' 
#' All components are derived from filaggrin protein breakdown and are critical
#' for skin barrier function, hydration, and pH maintenance.

analyzeNMF <- function(nmf_data, meta, out_dir = NULL) {
  
  # Initialize list for output 
  results <- list()
  
  # Merge NMF data with metadata, filter for relevant skin types
  df_long <- nmf_data %>% 
    left_join(meta, by = "sample") %>% 
    filter(skin_type %in% c("LE", "NL")) %>%
    # Add pseudocount and log-transform for modeling
    mutate(
      conc_corrected_for_log = ifelse(conc_corrected <= 0, NA_real_, conc_corrected),
      conc_log = log(conc_corrected_for_log),
      visit_rel = as.numeric(visit),
      visit_rel = case_when(
        visit_rel > 5 ~ visit_rel - 5,
        TRUE ~ visit_rel
      )
    )

  # Define expected NMF component relationships for validation
  nmf_components <- list(
    individual = c("HIS", "PCA", "transUCA", "cisUCA"),
    composite = c("totalUCA", "totalNMF"),
    relationships = list(
      "totalUCA should equal transUCA + cisUCA",
      "totalNMF should be highest concentration", 
      "PCA typically most abundant individual component",
      "transUCA typically > cisUCA under normal conditions"
    )
  )
  
  cat("Analyzing NMF components:", paste(unique(df_long$feature), collapse = ", "), "\n")
  cat("NMF component relationships:\n")
  for (rel in nmf_components$relationships) {
    cat(" -", rel, "\n")
  }
  
  #---------------------------------------------
  # Dataset Characteristics and Quality Metrics 
  #---------------------------------------------
  
  cat("Calculating dataset characteristics and quality metrics...\n")
  
  # Basic dataset statistics
  results$dataset_overview <- list(
    total_samples = length(unique(df_long$sample)),
    unique_patients = length(unique(df_long$study_id)),
    nmf_components_measured = length(unique(df_long$feature)),
    timepoints = length(unique(df_long$visit)),
    total_measurements = nrow(df_long),
    study_periods = paste(unique(df_long$study_period), collapse = ", ")
  )
  
  # Sample distribution by condition and timepoint
  results$sample_distribution <- df_long %>%
    distinct(sample, .keep_all = TRUE) %>%
    count(skin_type, study_period, visit, name = "n_samples") %>%
    arrange(study_period, visit, skin_type)
  
  # Patient-level data completeness (paired samples per visit)
  results$patient_completeness <- df_long %>%
    distinct(sample, .keep_all = TRUE) %>%
    group_by(study_id, visit) %>%
    summarise(
      has_paired_at_visit = all(c("LE", "NL") %in% skin_type),
      .groups = "drop"
    ) %>%
    group_by(study_id) %>%
    summarise(
      total_visits = n(),
      visits_with_pairs = sum(has_paired_at_visit),
      patient_completeness_rate = round(visits_with_pairs / total_visits * 100, 1),
      .groups = "drop"
    ) %>%
    summarise(
      patients_with_any_paired_visits = sum(visits_with_pairs > 0),
      patients_with_all_paired_visits = sum(visits_with_pairs == total_visits),
      mean_paired_visits_per_patient = round(mean(visits_with_pairs), 1),
      overall_visit_pairing_rate = round(mean(patient_completeness_rate), 1)
    )
  
  # NMF component detection and quality metrics
  results$nmf_quality <- df_long %>%
    group_by(feature, skin_type) %>%
    summarise(
      total_measurements = n(),
      detected_values = sum(!is.na(conc_corrected) & below_LOD == FALSE),
      missing_values = sum(is.na(conc_corrected) | below_LOD == TRUE),
      zero_values = sum(conc_corrected == 0, na.rm = TRUE),
      detection_rate_percent = round(detected_values / total_measurements * 100, 1),
      mean_concentration = round(mean(conc_corrected, na.rm = TRUE), 3),
      median_concentration = round(median(conc_corrected, na.rm = TRUE), 3),
      concentration_range = paste0(round(min(conc_corrected, na.rm = TRUE), 3), " - ", 
                                   round(max(conc_corrected, na.rm = TRUE), 3)),
      coefficient_variation = round(sd(conc_corrected, na.rm = TRUE) / mean(conc_corrected, na.rm = TRUE) * 100, 1),
      .groups = "drop"
    ) %>%
    arrange(desc(detection_rate_percent))
  
  # Component relationship validation
  results$component_relationships <- df_long %>%
    filter(!is.na(conc_corrected)) %>%
    select(sample, study_id, visit, skin_type, feature, conc_corrected) %>%
    pivot_wider(names_from = feature, values_from = conc_corrected) %>%
    mutate(
      # Calculate expected relationships where data available
      calculated_totalUCA = ifelse(!is.na(transUCA) & !is.na(cisUCA), 
                                   transUCA + cisUCA, NA),
      totalUCA_matches = ifelse(!is.na(totalUCA) & !is.na(calculated_totalUCA),
                               abs(totalUCA - calculated_totalUCA) < 0.001, NA),
      trans_cis_ratio = ifelse(!is.na(transUCA) & !is.na(cisUCA) & cisUCA > 0,
                              transUCA / cisUCA, NA),
      pca_abundance_rank = rank(-PCA, na.last = "keep"),
      nmf_abundance_rank = rank(-totalNMF, na.last = "keep")
    ) %>%
    summarise(
      samples_analyzed = n(),
      totalUCA_relationship_valid = sum(totalUCA_matches, na.rm = TRUE),
      totalUCA_relationship_invalid = sum(!totalUCA_matches, na.rm = TRUE),
      mean_trans_cis_ratio = round(mean(trans_cis_ratio, na.rm = TRUE), 2),
      median_trans_cis_ratio = round(median(trans_cis_ratio, na.rm = TRUE), 2),
      samples_where_PCA_most_abundant = sum(pca_abundance_rank == 1, na.rm = TRUE),
      samples_where_totalNMF_highest = sum(nmf_abundance_rank == 1, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Calculate relative abundance for each feature per sample
  results$nmf_rel_abund <- df_long %>%
    filter(grepl("(trans|cis)UCA|PCA|HIS", feature)) %>%
    group_by(sample) %>%
    mutate(
      total_conc = sum(conc_corrected, na.rm = TRUE),
      rel_abund = ifelse(!is.na(conc_corrected) & total_conc > 0,
                             conc_corrected / total_conc,
                             NA)
    ) %>%
    ungroup() %>% 
    dplyr::select(sample, feature, conc_corrected, rel_abund)

  cat("Dataset overview complete.\n")
  
  #---------------------------------------------
  # Statistical Analysis: Mixed Effects Models 
  #---------------------------------------------
  
  cat("Fitting mixed effects models for each NMF component...\n")
  
  # Fit linear mixed effects models for each NMF component
  model_results <- list()
  models <- list()
  
  for (nmf_component in unique(df_long$feature)) {
    cat("Fitting model for", nmf_component, "\\n")
    
    # Subset data for this component
    nmf_subset <- df_long %>% 
      filter(feature == nmf_component, !is.na(conc_log), below_LOD == FALSE)
    
    # Skip if insufficient data
    if (nrow(nmf_subset) < 20) {
      cat("  Insufficient data for", nmf_component, "- skipping model\n")
      next
    }
    
    # Fit the mixed effects model
    # Model: log(concentration) ~ visit*skin_type*period + (1|patient)
    tryCatch({
      model <- lmerTest::lmer(
        conc_log ~ visit_rel * skin_type * study_period + (1|study_id), 
        data = nmf_subset
      )
      
      # Store results
      model_results[[nmf_component]] <- broom.mixed::tidy(model, effects = "fixed") %>% 
        mutate(feature = nmf_component)
      
      models[[nmf_component]] <- model
      
    }, error = function(e) {
      cat("  Error fitting model for", nmf_component, ":", e$message, "\n")
      model_results[[nmf_component]] <- tibble(
        feature = nmf_component,
        term = "model_failed",
        estimate = NA,
        std.error = NA,
        statistic = NA,
        p.value = NA,
        error_message = e$message
      )
    })
  }
  
  # Combine model results and apply multiple testing correction
  model_results_combined <- 
    bind_rows(model_results, .id = "feature") %>% 
    relocate("feature") %>% 
    filter(!term == "(Intercept)", term != "model_failed") %>% 
    group_by(term) %>% 
    mutate(
      padj = p.adjust(p.value, "fdr")
    ) %>%
    ungroup()

      #---------------------------------------------
      # Day-wise t-test: Patient Groups vs Healthy Controls
      #---------------------------------------------
        cat("Performing day-wise t-tests vs healthy controls...\n")
        # Only keep samples with skin_type info and numeric concentration
        nmf_merged <- nmf_data %>%
          left_join(meta, by = "sample") %>%
          filter(!is.na(skin_type), !is.na(conc_corrected), !is.na(visit))

        # Run t-test for each feature, skin_type (LE/NL), and visit vs healthy controls (SK)
        nmf_ttest_results <- nmf_merged %>%
          filter(skin_type %in% c("LE", "NL")) %>%
          group_by(feature, skin_type, visit) %>%
          do({
            patient_vals <- .$conc_corrected
            healthy_vals <- nmf_merged$conc_corrected[
              nmf_merged$skin_type == "SK" &
              nmf_merged$feature == unique(.$feature) &
              nmf_merged$visit == "01"
            ]
            # Only run t-test if both groups have at least 2 non-missing values
            if (sum(!is.na(patient_vals)) >= 2 && sum(!is.na(healthy_vals)) >= 2) {
              broom::tidy(t.test(patient_vals, healthy_vals))
            } else {
              tibble(
                estimate = NA_real_,
                statistic = NA_real_,
                p.value = NA_real_,
                conf.low = NA_real_,
                conf.high = NA_real_,
                method = "t-test",
                alternative = "two.sided"
              )
            }
          }) %>%
          ungroup()
        # Adjust p-values for multiple testing (FDR)
        nmf_ttest_results <- nmf_ttest_results %>%
          mutate(p_adj = p.adjust(p.value, method = "fdr"))
        results$daywise_vs_healthy <- nmf_ttest_results
  
  results$models <- models
  results$model_results <- model_results_combined
  
  #---------------------------------------------
  # Longitudinal Trend Analysis
  #---------------------------------------------
  
  cat("Analyzing longitudinal trends...\n")
  
  # Calculate visit-wise summary statistics for each component and skin type
  results$longitudinal_trends <- df_long %>%
    filter(!is.na(conc_corrected)) %>%
    group_by(feature, visit, skin_type, study_period) %>%
    summarise(
      n_samples = n(),
      mean_conc = mean(conc_corrected, na.rm = TRUE),
      median_conc = median(conc_corrected, na.rm = TRUE),
      sd_conc = sd(conc_corrected, na.rm = TRUE),
      se_conc = sd_conc / sqrt(n_samples),
      q25_conc = quantile(conc_corrected, 0.25, na.rm = TRUE),
      q75_conc = quantile(conc_corrected, 0.75, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(feature, study_period, visit, skin_type)
  
  # Patient-level longitudinal changes
  results$patient_longitudinal_changes <- df_long %>%
    filter(!is.na(conc_corrected)) %>%
    select(study_id, visit, skin_type, study_period, feature, conc_corrected) %>%
    group_by(study_id, skin_type, feature) %>%
    arrange(visit) %>%
    do({
      data <- .

      # Calculate slope if sufficient visits
      if (nrow(data) >= 3) {
        slope_model <- lm(conc_corrected ~ as.numeric(visit), data = data)
        slope_val <- coef(slope_model)[2]
      } else {
        slope_val <- NA_real_
      }

      tibble(
        n_visits = nrow(data),
        baseline_conc = first(data$conc_corrected),
        final_conc = last(data$conc_corrected),
        max_conc = max(data$conc_corrected),
        min_conc = min(data$conc_corrected),
        total_change = last(data$conc_corrected) - first(data$conc_corrected),
        percent_change = ifelse(first(data$conc_corrected) > 0, 
                               (last(data$conc_corrected) - first(data$conc_corrected)) / first(data$conc_corrected) * 100, NA_real_),
        trend_slope = slope_val
      )
    }) %>%
    ungroup()
  
  #---------------------------------------------
  # Skin Type Comparisons
  #---------------------------------------------
  
  cat("Analyzing skin type differences...\n")
  
 
# Paired t-tests for LE vs NL at each visit for each component
results$skin_type_comparisons <- df_long %>%
  filter(!is.na(conc_corrected)) %>%
  group_by(feature, visit) %>%
  do({
    data <- .
    # Check if we have paired data (both LE and NL for same patients)
    paired_patients <- data %>%
      group_by(study_id) %>%
      summarise(has_both = all(c("LE", "NL") %in% skin_type)) %>%
      filter(has_both) %>%
      pull(study_id)
    
    if (length(paired_patients) >= 5) {
      paired_data <- data %>%
        filter(study_id %in% paired_patients) %>%
        select(study_id, skin_type, conc_corrected) %>%
        pivot_wider(names_from = skin_type, values_from = conc_corrected) %>%
        filter(!is.na(LE), !is.na(NL))
      
      if (nrow(paired_data) >= 5) {
        test_result <- t.test(paired_data$LE, paired_data$NL, paired = TRUE)
        tibble(
          test_type = "paired_t_test",
          n_pairs = nrow(paired_data),
          mean_diff_LE_minus_NL = test_result$estimate,
          t_statistic = test_result$statistic,
          p_value = test_result$p.value,
          ci_lower = test_result$conf.int[1],
          ci_upper = test_result$conf.int[2]
        )
      } else {
        # Fallback to unpaired test if insufficient paired data
        le_data <- data$conc_corrected[data$skin_type == "LE"]
        nl_data <- data$conc_corrected[data$skin_type == "NL"]
        
        if (length(le_data) >= 3 && length(nl_data) >= 3) {
          test_result <- t.test(le_data, nl_data)
          tibble(
            test_type = "unpaired_t_test",
            n_pairs = NA,
            mean_diff_LE_minus_NL = test_result$estimate[1] - test_result$estimate[2],
            t_statistic = test_result$statistic,
            p_value = test_result$p.value,
            ci_lower = test_result$conf.int[1],
            ci_upper = test_result$conf.int[2]
          )
        } else {
          tibble(
            test_type = "insufficient_data",
            n_pairs = NA,
            mean_diff_LE_minus_NL = NA,
            t_statistic = NA,
            p_value = NA,
            ci_lower = NA,
            ci_upper = NA
          )
        }
      }
    } else {
      # Fallback to unpaired test if insufficient paired data
      le_data <- data$conc_corrected[data$skin_type == "LE"]
      nl_data <- data$conc_corrected[data$skin_type == "NL"]
      
      if (length(le_data) >= 3 && length(nl_data) >= 3) {
        test_result <- t.test(le_data, nl_data)
        tibble(
          test_type = "unpaired_t_test",
          n_pairs = NA,
          mean_diff_LE_minus_NL = test_result$estimate[1] - test_result$estimate[2],
          t_statistic = test_result$statistic,
          p_value = test_result$p.value,
          ci_lower = test_result$conf.int[1],
          ci_upper = test_result$conf.int[2]
        )
      } else {
        tibble(
          test_type = "insufficient_data",
          n_pairs = NA,
          mean_diff_LE_minus_NL = NA,
          t_statistic = NA,
          p_value = NA,
          ci_lower = NA,
          ci_upper = NA
        )
      }
    }
  }) %>%
  ungroup() %>%
  group_by(feature) %>%
  mutate(
    padj = p.adjust(p_value, "fdr")
  ) %>%
  ungroup()
  
  #---------------------------------------------
  # Export Results
  #---------------------------------------------
  
  if (!is.null(out_dir)) {
    if (!dir.exists(out_dir)) {
      dir.create(out_dir, recursive = TRUE)
    }
    
    cat("Saving results to:", out_dir, "\n")
    
    # Export all analysis results
    write_csv(bind_rows(results$dataset_overview), 
              file.path(out_dir, "nmf_dataset_overview.csv"))
    write_csv(results$sample_distribution, 
              file.path(out_dir, "nmf_sample_distribution.csv"))
    write_csv(bind_rows(results$patient_completeness), 
              file.path(out_dir, "nmf_patient_completeness.csv"))
    write_csv(results$nmf_quality, 
              file.path(out_dir, "nmf_quality_metrics.csv"))
    write_csv(bind_rows(results$component_relationships), 
              file.path(out_dir, "nmf_component_relationships.csv"))
    write_csv(results$model_results, 
              file.path(out_dir, "nmf_mixed_effects_results.csv"))
    write_csv(results$longitudinal_trends, 
              file.path(out_dir, "nmf_longitudinal_trends.csv"))
    write_csv(results$patient_longitudinal_changes, 
              file.path(out_dir, "nmf_patient_changes.csv"))
    write_csv(results$skin_type_comparisons, 
              file.path(out_dir, "nmf_skin_type_comparisons.csv"))
    write_csv(results$nmf_rel_abund, 
              file.path(out_dir, "nmf_rel_abund.csv"))          

    write_csv(results$daywise_vs_healthy, 
          file.path(out_dir, "nmf_daywise_vs_healthy.csv"))
    
    # Save the complete results object
    write_rds(results, file.path(out_dir, "nmf_analysis_complete.rds"))
    
    # Save model objects separately for future use
    if (length(models) > 0) {
      write_rds(models, file.path(out_dir, "nmf_mixed_effects_models.rds"))
    }
    
    cat("All NMF analysis results saved successfully.\n")
  }
  
  #---------------------------------------------
  # Summary Report
  #---------------------------------------------
  
  cat("\n" , "=== NMF ANALYSIS SUMMARY ===" , "\n")
  cat("Dataset: ", results$dataset_overview$total_samples, " samples from ", 
      results$dataset_overview$unique_patients, " patients\n")
  cat("Components: ", paste(unique(df_long$feature), collapse = ", "), "\n")
  cat("Study periods: ", results$dataset_overview$study_periods, "\n")
  cat("Patient pairing rate: ", results$patient_completeness$overall_visit_pairing_rate, "%\n")
  
  # Report model fitting success
  successful_models <- sum(!sapply(models, is.null))
  total_attempted <- length(unique(df_long$feature))
  cat("Mixed effects models: ", successful_models, "/", total_attempted, " fitted successfully\n")
  
  # Report significant effects
  if (nrow(results$model_results) > 0) {
    sig_effects <- results$model_results %>% 
      filter(padj < 0.05) %>% 
      nrow()
    cat("Significant effects (FDR < 0.05): ", sig_effects, "/", nrow(results$model_results), "\n")
  }
  
  cat("================================\n\n")
  
  return(results)
}

# Main -------------------------------

nmf_path <- file_paths[["nmf"]]
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))

nmf_data <- importNMF(nmf_path)

nmf_preprocessed <- preprocessNMF(nmf_data, 
  id_colname = "sample", 
  excl_samples = preprocessing_params[["nmf"]]$excl_samples, 
  remove_outliers = preprocessing_params[["nmf"]]$remove_outliers, 
  outlier_pcs = preprocessing_params[["nmf"]]$outlier_pcs,
  outlier_sd_thresh = preprocessing_params[["nmf"]]$outlier_sd_thresh, 
  out_dir = file.path(tab_dir, "nmf")
)

nmf_analyzed <- analyzeNMF(
  nmf_data, 
  meta, out_dir = file.path(tab_dir, "nmf")
)
