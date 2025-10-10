#------------------------------------------------------------------------------
# Analysis of Cytokine Data
#
#
# Setup -----------------------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))
#------------------------------------------------------------------------------

cyto <- read_delim(file.path(tab_dir, "01_cyto.csv"))
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))

importCytokine <- function(path) {
  features <- c("IL-18",
               "IL-22",
               "IL-31",
               "IL-33",
               "IL-8",
               "IP-10",
               "MDC", 
               "MIP-3alpha",
               "TARC",
               "VEGF-A",
               "IL-1alpha",
               "IL-1RA")

  #Import the data 
  ugly_data <- readxl::read_excel(path, sheet = "Results")
  standards <- readxl::read_excel(path, sheet = "Range information")

  #Extract protein concentration data 
  protein_data <- ugly_data[-1,c(1,2,3,5)]
  colnames(protein_data) <- c("sample", "Plates", "Protein_Plate_#", 
                              "Concentration_protein_µg/mL")

  # For each feature, get that column and the following two
  data_split<-
    lapply(features, function(x){
      index <- grep(x, colnames(ugly_data)) 
      data <- ugly_data[, c(index, index+1, index+2)] 
      colnames(data) <- c("Conc_pg/mL", "Range", "conc")
      data <- data[-1,]
      #join protein data
      data <- bind_cols(protein_data, data)
    })  

  #Set names for the list 
  names(data_split) <- features

  #Bind rows into single data frame
  data_tidy <- bind_rows(data_split, .id = "feature") %>% 
    mutate(sample = standardizeNames(sample, "cyto")) %>%
    mutate(across(contains("Conc", ignore.case = TRUE), as.numeric))
}

preprocessCyto <- function(cyto_data, remove_outliers, id_colname,
                               excl_samples=NULL,
                               outlier_pcs= 2, 
                               outlier_sd_thresh=6, 
                               out_dir = NULL) {
  df_cyto <- cyto_data
  
  #Remove if specified in excl_list
  if (length(excl_samples) > 0) {
    df_cyto <- cyto_data %>% filter(!sample %in% excl_samples)
    removed_samples <- setdiff(cyto_data$sample, df_cyto$sample)
    message(paste0("Removed samples (in exclude list): ", removed_samples))
  } 

  # Remove measurements with missing values 
  if (!nrow(df_cyto) == nrow(na.omit(df_cyto))) {
  message(paste0("Removing ", nrow(df_cyto) - nrow(na.omit(df_cyto)), " measurements with NA values"))
  df_cyto <- na.omit(df_cyto)
  } 

  if(remove_outliers){
    df_scale <- df_cyto %>% 
      pivot_wider(id_cols = "sample", names_from = "feature", values_from = "conc") %>% 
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
      message(paste0("Identified Outliers with PCA: ", outliers))
      outliers <- gsub("PC[0-9]+/.", "", outliers)
      df_cyto <- df_cyto %>% filter(!(sample %in% outliers))

    } else{
      message("No cyto outliers identified with PCA..continuing")
      df_cyto
    }

  }
      # Export Results 
  if (!is.null(out_dir)) {
    if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
    
    # Export long, preprocessed data
    write_delim(df_cyto, file.path(out_dir, "cyto_preprocessed_long.csv"))
  }

  return(df_cyto)
}


analyzeCytokine <- function(cyto_data, meta, pseudocount = 0, out_dir = NULL) {
  #initialize list for output 
  results <- list()
  
  #Pivot Cytokine data longer
  df_long <- cyto_data %>% 
    left_join(meta, by = "sample") %>% 
    filter(skin_type %in% c("LE", "NL"))

  #---------------------------------------------
  # Dataset Characteristics and Quality Metrics 
  # --------------------------------------------
  cat("Calculating dataset characteristics and quality metrics...\n")
  
  # Basic dataset statistics
  results$dataset_overview <- list(
    total_samples = length(unique(df_long$sample)),
    unique_patients = length(unique(df_long$study_id)),
    cytokines_measured = length(unique(df_long$feature)),
    timepoints = length(unique(df_long$visit)),
    total_measurements = nrow(df_long)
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
  
  # Cytokine detection and quality metrics
  results$cytokine_quality <- df_long %>%
    group_by(feature, skin_type) %>%
    summarise(
      total_measurements = n(),
      detected_values = sum(!is.na(conc) & !grepl("^Below", Range)),
      missing_values = sum(is.na(conc)),
      below_detection = sum(grepl("^Below", Range), na.rm = TRUE),
      detection_rate_percent = round(detected_values / total_measurements * 100, 1),
      mean_concentration = round(mean(conc, na.rm = TRUE), 3),
      median_concentration = round(median(conc, na.rm = TRUE), 3),
      concentration_range = paste0(round(min(conc, na.rm = TRUE), 3), " - ", 
                                   round(max(conc, na.rm = TRUE), 3)),
      coefficient_variation = round(sd(conc, na.rm = TRUE) / mean(conc, na.rm = TRUE) * 100, 1),
      .groups = "drop"
    ) %>%
    arrange(desc(detection_rate_percent))
  
  cat("Dataset overview complete.\n")
  #---------------------------------------------
  # Statistical Analysis: Mixed Effects Models 
  # --------------------------------------------

  # Fit linear mixed effects models for each cytokine
  model_results <- list()
  models <- list()

  pseudocount <- 0.001

  for (cytokine in unique(df_long$feature)) {
    cat("Fitting model for", cytokine, "\n")

    #Subset Data 
    cyto_data <- df_long %>% filter(feature == cytokine)

    #Fit the model 
    model <- lmerTest::lmer(
      log(conc + 1) ~ visit_rel * skin_type * study_period + (1|study_id), 
      data = cyto_data
    )

    # Store results
    model_results[[cytokine]] <- broom.mixed::tidy(model, effects = "fixed") %>% 
      mutate(feature = cytokine)

    models[[cytokine]] <- model
  }

  model_results <- 
    bind_rows(model_results, .id = "feature") %>% 
      relocate("feature") %>% 
      filter(!term=="(Intercept)") %>% 
      group_by(term) %>% 
      mutate(
        padj = p.adjust(p.value, "fdr")
      ) %>%
      ungroup()

  results$models <- models
  results$model_results <- model_results

  # Pairwise emmeans: LE vs NL for each visit_rel and study_period, for each cytokine
  emmeans_results <- lapply(names(models), function(cytokine) {
    model <- models[[cytokine]]
    periods <- unique(model@frame$study_period)
    visits <- sort(unique(model@frame$visit_rel))
    period_visit_contrasts <- lapply(periods, function(period) {
      lapply(visits, function(v) {
        emm <- emmeans::emmeans(model, ~ skin_type,
          at = list(visit_rel = v, study_period = period))
        pairs <- as.data.frame(emmeans::contrast(emm, method = "pairwise"))
        pairs$feature <- cytokine
        pairs$visit_rel <- v
        pairs$study_period <- period
        pairs
      })
    })
    dplyr::bind_rows(unlist(period_visit_contrasts, recursive = FALSE))
  })
  emmeans_df <- dplyr::bind_rows(emmeans_results)
  
  #Multiple testing correction 
  emmeans_df$padj <- p.adjust(emmeans_df$p.value, method = "fdr")
  results$emmeans_pairwise <- emmeans_df

    # Export Results 
  if (!is.null(out_dir)) {
    if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
    
    # Export key results
    write_csv(results$sample_distribution, file.path(out_dir, "sample_distribution.csv"))
    write_csv(results$cytokine_quality, file.path(out_dir, "cytokine_quality.csv"))
    write_csv(results$model_results, file.path(out_dir, "model_results.csv"))
    write_csv(results$model_results %>% filter(padj < 0.05), file.path(out_dir, "model_results_sig.csv"))
    write_csv(emmeans_df, file.path(out_dir, "emmeans_pairwise.csv"))
    write_rds(results, file.path(out_dir, "cytokine_analysis.rds"))
  }

  return(results)
}

#---------------------------
# Main
#---------------------------
cyto <- importCytokine(file_paths[["cyto"]])

cyto_preproc <- preprocessCyto(cyto, 
  remove_outliers = TRUE, 
  id_colname = "sample", 
  out_dir = file.path(tab_dir, "cyto"))

cyto_res <- analyzeCytokine(cyto_preproc, meta, 
  pseudocount = 0.001, 
  out_dir = file.path(tab_dir, "cyto"))

