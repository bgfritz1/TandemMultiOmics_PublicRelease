#------------------------------------------------------------------------------
# Calculate Basic Microbiome Alpha and Beta Diversity Statistics
#
#
# Setup -----------------------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))
#------------------------------------------------------------------------------

# Import Data 

micro <- readRDS(file.path(tab_dir, "01_microbiome_preprocessed.rds"))
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))

# Add Metadata to ps object 

sample_data(micro) <- meta %>% 
  filter(sample %in% sample_names(micro)) %>% 
  arrange(match(sample, sample_names(micro))) %>% 
  column_to_rownames("sample")

# Make a table of the ASV names
df_asv_names <- data.frame(tax_table(micro)) %>%
  rownames_to_column("taxa") %>% 
  mutate(bac_name = case_when(
    !is.na(Species) ~ paste0(Genus, " ", Species, "(", taxa, ")"),
    !is.na(Genus) & is.na(Species) ~ paste0(Genus, " spp.", "(", taxa, ")"), 
    TRUE ~ "No Genus Assigned"
  )) %>% 
  select(taxa, Genus, bac_name)


# Function to run differential abundance analysis
run_diff_abund <- function(ps_obj, formula_str, grouping_vars, filter_data = NULL) {
  # If filter provided, subset the data first
  if (!is.null(filter_data)) {
    ps_subset <- phyloseq::prune_samples(sample_names(ps_obj) %in% filter_data$sample, ps_obj)
  } else {
    ps_subset <- ps_obj
  }
  
  # Run DESeq2 analysis
  ds2 <- phyloseq::phyloseq_to_deseq2(ps_subset, as.formula(formula_str))
  ds2 <- DESeq2::DESeq(ds2, test="Wald", fitType="parametric", parallel = TRUE)
  
  # Extract results for each specified grouping variable
  result_list <- list()
  for (group_var in grouping_vars) {
    res <- DESeq2::results(ds2, name=group_var)
    res_df <- as.data.frame(res) %>%
      rownames_to_column("taxa") %>%
      arrange(padj) %>%
      filter(!is.na(padj))
    result_list[[group_var]] <- res_df
  }
  
  return(result_list)
}

# Define a function for running the analysis ---------------------------------

analyze_microbiome <- function(micro_ps,
  n_kmeans_clust = 3, 
  alpha_metrics = c("Observed", "Shannon", "Simpson"), 
  out_dir = NULL){

  # Initialize a list to store the results 
  results <- list()

  # 1. Calculate basic statistics about the dataset ------
  results$basic_stats <-  list(
    n_samples = nsamples(micro_ps),
    n_taxa = ntaxa(micro_ps),
    mean_reads_per_sample = mean(sample_sums(micro_ps)),
    sd_reads_per_sample = sd(sample_sums(micro_ps)),
    median_reads_per_sample = median(sample_sums(micro_ps)),
    min_reads = min(sample_sums(micro_ps)),
    max_reads = max(sample_sums(micro_ps))
  )

  #format as a df for output 
  df_basic_stats <- tibble(
    stat = names(results$basic_stats),
    value = unlist(results$basic_stats)
  )

  # 2. Calculate Group Statistics (skin_type, study_period, etc.-------------

  df_meta <- data.frame(sample_data(micro_ps))

  results$stats_per_patient <- df_meta %>% 
    mutate(ifelse(grepl("R", study_id), "nonAD", "AD")) %>%
    group_by(study_id) %>%
    summarize(sample_count = n()) %>%
    mutate(
      group = ifelse(grepl("R", study_id), "nonAD", "AD"),
      n_missing_samples = case_when(
        #Total sample = 21 for AD and 2 for controls
        group == "nonAD" ~ 2 - sample_count, 
        group == "AD" ~ 21 - sample_count
      )
    )
  
  # 3. Calculate Alpha Diversity --------------------------

  df_alpha <- estimate_richness(micro_ps, measures = alpha_metrics)

  results$diversity$df_alpha <- df_alpha %>% rownames_to_column("sample")

    # Merge with metadata
  df_alpha_meta <- df_alpha %>%
    rownames_to_column("sample") %>%
    left_join(df_meta %>% rownames_to_column("sample"), by = "sample")

  results$alpha$df_alpha_meta <- df_alpha_meta

  # 4. Calculate Beta Diversity --------------------------
  micro_ps_relabund <- transform_sample_counts(micro_ps, function(x) x / sum(x))
  beta_div <- as.matrix(vegdist(otu_table(micro_ps_relabund), method = "bray"))

  results$beta$dist <- beta_div

  # 5. Calculate K-means Clusters -------------------------

  # Run PCA on the distances
  beta_ord <- cmdscale(beta_div, k = 2, eig = TRUE)

  results$beta$ord <- beta_ord
  
  #Set seed for reproducible clustering
  set.seed(project_seed)
  
  # Run kmeans on the first two PCs
  beta_kmeans <- kmeans(beta_ord$points[,1:2], centers = n_kmeans_clust)

  results$kmeans <- tibble(
    sample = names(beta_kmeans$cluster), 
    cluster = beta_kmeans$cluster
  )

  # 4. Alpha Diversity - Linear Mixed-Effects Model -------------------------

  # Join cluster information with alpha diversity data
  df_alpha_with_clusters <- df_alpha_meta %>% 
    filter(skin_type %in% c("LE", "NL")) %>%
    left_join(
      data.frame(
        sample = names(beta_kmeans$cluster), 
        cluster = factor(beta_kmeans$cluster)
      ), 
      by = "sample"
    ) %>%
  # Convert numeric variables for modeling
    mutate(
      skin_type = factor(skin_type, levels = c("LE", "NL")),
      cluster = factor(cluster), 
      visit = as.numeric(visit), 
      visit_centered = ifelse(visit >= 6, visit - 6, visit - 1),
      period_num = ifelse(study_period == "flare", 0, 1)
    )

  results$alpha$df_alpha_with_clusters <- df_alpha_with_clusters

  alpha_models = list()

  # Model Alpha Diversity
  for(period in c("flare", "treatment")){

    #Set up the models 

    # Base model - high heteroscedasticity - See Diagnostic Plots
    lmm_alpha <- lmerTest::lmer(Shannon ~ visit_centered * skin_type + (1 | study_id), 
      data = df_alpha_with_clusters %>% filter(study_period == period)
    )

    # Improved model to model variance per patient to account for heteroscedasticity   
    lmm_alpha_var <- nlme::lme(Shannon ~ visit_centered * skin_type,
    random = ~ 1 | study_id,
    weights = nlme::varIdent(form = ~ 1 | study_id),  # This gives each patient their own variance parameter
    data = df_alpha_with_clusters %>% filter(study_period == period),
    control = nlme::lmeControl(opt = "optim")
    )

    #Store the model outputs and results in a nested list 

    alpha_models[[period]] <- list(
      base = list(
        model = lmm_alpha,
        summary = broom.mixed::tidy(lmm_alpha, effects = "fixed") %>%
          mutate(model = "base", period = period)
      ),
      var = list(
        model = lmm_alpha_var,
        summary = broom.mixed::tidy(lmm_alpha_var, effects = "fixed") %>%
          mutate(model = "var", period = period)
      )
    )
  }

  #Save the results 
  results$alpha$models <- alpha_models

  results$alpha$model_summary <- bind_rows(
    alpha_models[["flare"]]$base$summary, 
    alpha_models[["flare"]]$var$summary,
    alpha_models[["treatment"]]$base$summary, 
    alpha_models[["treatment"]]$var$summary
  )


  # 5. Alpha Diversity Models by Cluster -------------------------

  # Run alpha diversity models for each cluster separately
  alpha_models_by_cluster <- list()

  for (clust in 1:n_kmeans_clust) {
    
    cluster_models <- list()
    
    for(period in c("flare", "treatment")){
    
    # Filter data for this cluster and period
    cluster_data <- df_alpha_with_clusters %>% 
      filter(study_period == period, cluster == clust)
    
    # Only proceed if we have enough data points
    if (nrow(cluster_data) > 5) {
      
      # Base model
      lmm_alpha <- lmerTest::lmer(Shannon ~ visit_centered * skin_type + (1 | study_id), 
      data = cluster_data
      )
      
      # Improved model with variance per patient
      lmm_alpha_var <- nlme::lme(Shannon ~ visit_centered * skin_type,
      random = ~ 1 | study_id,
      weights = nlme::varIdent(form = ~ 1 | study_id),
      data = cluster_data,
      control = nlme::lmeControl(opt = "optim")
      )
      
      # Store results
      cluster_models[[period]] <- list(
      base = list(
        model = lmm_alpha,
        summary = broom.mixed::tidy(lmm_alpha, effects = "fixed") %>%
        mutate(model = "base", period = period, cluster = clust)
      ),
      var = list(
        model = lmm_alpha_var,
        summary = broom.mixed::tidy(lmm_alpha_var, effects = "fixed") %>%
        mutate(model = "var", period = period, cluster = clust)
      )
      )
    }
    }
    
    alpha_models_by_cluster[[paste0("cluster_", clust)]] <- cluster_models
  }

  # Combine all cluster model summaries
  results$alpha$models_by_cluster <- alpha_models_by_cluster

  cluster_model_summaries <- list()
  for (clust in 1:n_kmeans_clust) {
    if (length(alpha_models_by_cluster[[paste0("cluster_", clust)]]) > 0) {
    for (period in names(alpha_models_by_cluster[[paste0("cluster_", clust)]])) {
      cluster_model_summaries <- append(cluster_model_summaries, 
      list(alpha_models_by_cluster[[paste0("cluster_", clust)]][[period]]$base$summary,
         alpha_models_by_cluster[[paste0("cluster_", clust)]][[period]]$var$summary))
    }
    }
  }

  results$alpha$model_summary_by_cluster <- bind_rows(cluster_model_summaries)

  # Calculate Prevalence of top species by cluster (only LE and NL) 

  rel_abund_by_cluster <- list()

  # Get cluster assignments for samples
  sample_clusters <- results$kmeans %>%
    column_to_rownames("sample")

  for (clust in 1:n_kmeans_clust) {

    # Get samples in this cluster
    cluster_samples <- df_alpha_with_clusters %>% filter(cluster == !!clust, skin_type %in% c("LE", "NL")) %>% pull(sample)
    cluster_samples <- intersect(cluster_samples, sample_names(micro_ps_relabund))

    if (length(cluster_samples) > 0) {

      # Subset the OTU table to this cluster's samples
      cluster_otu <- otu_table(micro_ps_relabund)[cluster_samples, , drop = FALSE]

      # Calculate mean relative abundance for this cluster
      cluster_mean_abund <- apply(otu_table(micro_ps_relabund)[cluster_samples, , drop = FALSE], 2, mean)

      # Compute mean, standard deviation, and median for each taxon
      cluster_stats <- data.frame(
        taxa = colnames(cluster_otu),
        mean = apply(cluster_otu, 2, mean),
        sd = apply(cluster_otu, 2, sd),
        median = apply(cluster_otu, 2, median)
      )
      # Get top 10 taxa by mean abundance
      top_taxa <- cluster_stats[order(-cluster_stats$mean), ][1:10, ]

      # Add cluster ID
      top_taxa$cluster <- clust

      # Save to list
      rel_abund_by_cluster[[paste0("cluster_", clust)]] <- top_taxa
    }
  }

  # Combine results
  results$rel_abundance_by_cluster <- bind_rows(rel_abund_by_cluster) %>% 
    left_join(df_asv_names, by = "taxa")
  

  # Test cluster associations with clinical variables -------------------------

  # Merge cluster data with metadata
  cluster_associations <- results$kmeans %>%
    left_join(df_meta %>% rownames_to_column("sample"), by = "sample") %>%
    left_join(read_delim(file.path(tab_dir, "tlss", "df_tlss_response.csv")), by = "study_id") %>%
    filter(skin_type %in% c("LE", "NL")) %>%
    filter(!is.na(cluster))

  # Test associations
  association_tests <- list()

  # Chi-square test for skin_type
  if (length(unique(cluster_associations$skin_type)) > 1) {
    association_tests$skin_type <- chisq.test(cluster_associations$cluster, cluster_associations$skin_type)
  }

  # Chi-square test for study_period
  if (length(unique(cluster_associations$study_period)) > 1) {
    association_tests$study_period <- chisq.test(cluster_associations$cluster, cluster_associations$study_period)
  }

  # Chi-square test for flare_progression
  if (length(unique(cluster_associations$flare_progression)) > 1) {
    association_tests$flare_progression <- chisq.test(cluster_associations$cluster, cluster_associations$flare_progression)
  }

  # ANOVA for visit (treat as continuous)
  if (length(unique(cluster_associations$visit)) > 1) {
    association_tests$visit <- aov(as.numeric(visit) ~ cluster, data = cluster_associations)
  }

  # Chi-square test for study_id (grouped by patient)
  if (length(unique(cluster_associations$study_id)) > 1) {
    association_tests$study_id <- chisq.test(cluster_associations$cluster, cluster_associations$study_id)
  }

  # ANOVA for total_tlss
  if (sum(!is.na(cluster_associations$total_tlss)) > 10) {
    association_tests$total_tlss <- aov(total_tlss ~ cluster, data = cluster_associations)
  }

  # Extract p-values
  results$cluster_associations <- tibble(
    variable = names(association_tests),
    p_value = sapply(association_tests, function(x) {
      if (inherits(x, "htest")) x$p.value else summary(x)[[1]][["Pr(>F)"]][1]
    }),
    test_type = sapply(association_tests, function(x) {
      if (inherits(x, "htest")) "chi-square" else "ANOVA"
    })
  ) %>% mutate(padj = p.adjust(p_value))

  # Dynamic version that adapts to whatever levels flare_progression has
  flare_levels <- unique(cluster_associations$flare_progression[!is.na(cluster_associations$flare_progression)])

  cluster_summary <- cluster_associations %>%
    select(cluster, skin_type, study_period, flare_progression, total_tlss) %>%
    group_by(cluster) %>%
    summarise(
      n_total = n(),
      # Skin type
      skin_type_summary = paste(sapply(c("LE", "NL"), function(x) 
        paste0(round(100 * sum(skin_type == x, na.rm = TRUE) / n(), 1), "% ", x)), collapse = ", "),
      # Study period
      period_summary = paste(sapply(c("flare", "treatment"), function(x) 
        paste0(round(100 * sum(study_period == x, na.rm = TRUE) / n(), 1), "% ", x)), collapse = ", "),
      # Flare progression (dynamic)
      progression_summary = paste(sapply(flare_levels, function(x) 
        paste0(round(100 * sum(flare_progression == x, na.rm = TRUE) / n(), 1), "% ", x)), collapse = ", "),
      # TLSS
      tlss_summary = paste0(round(mean(total_tlss, na.rm = TRUE), 1), " ± ", 
                           round(sd(total_tlss, na.rm = TRUE), 1)),
      .groups = 'drop'
    )

  results$cluster_summary <- cluster_summary

  # Patient stability within clusters, split by skin type
  patient_stability <- cluster_associations %>%
    group_by(study_id, skin_type) %>%
    summarise(
      n_visits = n(),
      n_clusters = n_distinct(cluster),
      stability = max(table(cluster)) / n(),
      dominant_cluster = names(sort(table(cluster), decreasing = TRUE))[1],
      .groups = 'drop'
    ) %>%
    arrange(study_id, skin_type)

  results$cluster_stability <- patient_stability

  # TLSS Linear Mixed-Effects Models by Cluster -------------------------
  
  # Get TLSS longitudinal data and merge with cluster assignments
  tlss_longitudinal <- cluster_associations %>%
    filter(skin_type == "LE") %>% 
    filter(!is.na(cluster), !is.na(total_tlss)) %>%
    mutate(
      cluster = factor(cluster),
      visit_centered = visit_rel,
      period_num = ifelse(study_period == "flare", 0, 1)
    )
  
  # Fit TLSS models for each period
  tlss_models <- list()
  
  for(period in c("flare", "treatment")){
    period_data <- tlss_longitudinal %>% filter(study_period == period)
    
    if(nrow(period_data) > 10) {
      # Model with cluster interactions
      lmm_tlss <- lmerTest::lmer(total_tlss ~ visit_centered * cluster + (1 | study_id), 
                                data = period_data)
      
      # Try variance model with error handling
      lmm_tlss_var <- tryCatch({
        nlme::lme(total_tlss ~ visit_centered * cluster,
                 random = ~ 1 | study_id,
                 weights = nlme::varIdent(form = ~ 1 | study_id),
                 data = period_data,
                 control = nlme::lmeControl(opt = "optim", maxIter = 100))
      }, error = function(e) {
        # Fallback to simpler model
        nlme::lme(total_tlss ~ visit_centered * cluster,
                 random = ~ 1 | study_id,
                 data = period_data,
                 control = nlme::lmeControl(opt = "optim"))
      })
      
      tlss_models[[period]] <- list(
        base = list(
          model = lmm_tlss,
          summary = broom.mixed::tidy(lmm_tlss, effects = "fixed") %>%
            mutate(model = "base", period = period)
        ),
        var = list(
          model = lmm_tlss_var,
          summary = broom.mixed::tidy(lmm_tlss_var, effects = "fixed") %>%
            mutate(model = "var", period = period)
        )
      )
    }
  }
  
  # Combine TLSS model summaries
  results$tlss_models <- tlss_models
  results$tlss_model_summary <- bind_rows(
    tlss_models[["flare"]]$base$summary,
    tlss_models[["flare"]]$var$summary,
    tlss_models[["treatment"]]$base$summary,
    tlss_models[["treatment"]]$var$summary
  )
  
  # Generate predictions for plotting
  tlss_predictions <- list()
  
  for(period in c("flare", "treatment")){
    if(!is.null(tlss_models[[period]])) {
      # Create prediction grid
      pred_data <- expand.grid(
        visit_centered = seq(min(tlss_longitudinal$visit_centered[tlss_longitudinal$study_period == period]),
                           max(tlss_longitudinal$visit_centered[tlss_longitudinal$study_period == period]),
                           length.out = 50),
        cluster = factor(1:n_kmeans_clust),
        study_id = NA  # For population-level predictions
      )
      
      # Get predictions from the variance model (preferred)
      pred_data$predicted_tlss <- predict(tlss_models[[period]]$var$model, 
                                         newdata = pred_data, 
                                         level = 0)  # Population level
      pred_data$period <- period
      
      tlss_predictions[[period]] <- pred_data
    }
  }
  
  results$tlss_predictions <- bind_rows(tlss_predictions)
  results$tlss_predictions <- bind_rows(tlss_predictions)
  results$tlss_longitudinal <- tlss_longitudinal



  # Beta Diversity ----------------- 
  # Q1. (all samples) For flare and treatment, does beta composition change over time, between skin types? 

  # Run adonis2 for flare and treatment 
  res_adonis <- list()

  for (period in c("flare", "treatment")){
    analysis_name <- paste0(period, "_all")
    
    # Get samples  
    df_adonis <- df_meta %>% 
      filter(study_period == period & skin_type %in% c("LE", "NL")) %>% 
      rownames_to_column("sample") %>% 
      left_join( #add clusters for later
        results$kmeans,
        by = "sample") 
    
    sel_samples <- df_adonis$sample

    # Run the Adonis Model
    res_adonis[[analysis_name]] <- adonis2(
      beta_div[sel_samples, sel_samples] ~ visit_rel + skin_type + visit:skin_type, 
      data = df_adonis, 
      strata = df_adonis$study_id,
      by = "terms"
    )

    # Also run the model for individual clusters
    for (clust in 1:n_kmeans_clust){
      analysis_name <- paste0(period, "_cluster", clust)
      df_adonis_clust <- df_adonis %>% filter(cluster == clust) 
      sel_samples <- df_adonis_clust %>% pull(sample)

      res_adonis[[analysis_name]] <- adonis2(
        beta_div[sel_samples, sel_samples] ~ visit_rel + skin_type + visit:skin_type, 
        data = df_adonis_clust, 
        strata = df_adonis_clust$study_id,
        by = "terms"
      )
    }
  }

  results$adonis <- res_adonis


  # Export Results 
  if (!is.null(out_dir)) {
    if (!dir.exists(out_dir)) {
      dir.create(out_dir)
    }
    write_csv(df_basic_stats, file.path(out_dir, "basic_stats.csv"))
    write_csv(data.frame(otu_table(micro_ps_relabund)) %>% rownames_to_column("sample"), file.path(out_dir, "micro_relabund.csv"))
    write_csv(results$stats_per_patient, file.path(out_dir, "basic_stats_patients.csv"))
    write_csv(results$alpha$df_alpha_meta, file.path(out_dir, "df_alpha_diversity_inclmeta.csv"))
    write_csv(results$alpha$model_summary, file.path(out_dir, "alpha_model_summary.csv"))
    write_csv(data.frame(as.matrix(results$beta$dist)) %>% 
      rownames_to_column("sample"), file.path(out_dir, "df_beta_diversity.csv"))
    write_csv(data.frame(results$kmeans), file.path(out_dir, "beta_kmeans.csv"))
    write_rds(results, file.path(out_dir, "analysis.rds"))
    write_csv(results$cluster_associations, file.path(out_dir, "cluster_associations.csv"))
    write_csv(results$cluster_stability, file.path(out_dir, "cluster_stability.csv"))
    write_csv(results$rel_abundance_by_cluster, file.path(out_dir, "top_taxa_cluster.csv"))
    write_csv(results$alpha$model_summary_by_cluster, file.path(out_dir, "alpha_model_summary_byCluster.csv"))
    write_csv(results$tlss_predictions, file.path(out_dir, "tlss_predictions.csv"))
    write_csv(results$tlss_model_summary, file.path(out_dir, "tlss_model_summary.csv"))
    write_csv(results$tlss_longitudinal, file.path(out_dir, "tlss_longitudinal_data.csv"))
  }

  return(results)
}

# Main -------------------------------------------------------------

# Run with all samples 
output <- analyze_microbiome(micro, out_dir = file.path(tab_dir, "micro/"))


# Run only with "optimal" AD participants and controls

# optimal_patients <- 
  # read_delim(file.path(tab_dir, "tlss", "df_tlss_response.csv")) %>% 
  # filter(flare_progression == "optimal") %>% pull(study_id)
# 
#control_patients <- grep("R", unique(meta$study_id), value = TRUE)
#
#output_optimal <- analyze_microbiome(
#  microViz::ps_filter(micro, study_id %in% c(optimal_patients, control_patients)), 
#  out_dir = file.path(tab_dir, "micro_optimal/")
#)
#

#Output the results 
write_rds(output, file.path(tab_dir, "micro", "microbiome_all.rds"))
#write_rds(output_optimal, file.path(tab_dir, "micro_optimal", "microbiome_optimal.rds"))

# Calculate and export model evaluation statistics
library(performance)

# Function to calculate and export model statistics
export_model_stats <- function(model, out_path) {
  # Calculate R² values
  r2 <- r2_nakagawa(model)

  # Extract variance components
  variance_components <- as.data.frame(VarCorr(model))
  random_variance <- variance_components$vcov[variance_components$grp == "study_id"]
  residual_variance <- attr(VarCorr(model), "sc")^2

  # Calculate ICC
  icc_val <- random_variance / (random_variance + residual_variance)

  # Create a table of model evaluation statistics
  eval_table <- data.frame(
    Metric = c("Marginal R²", "Conditional R²", "Intra-class Correlation Coefficient (ICC)"),
    Value = c(round(r2$R2_marginal, 4), round(r2$R2_conditional, 4), round(icc_val, 4))
  )

  # Export the table
  write_csv(eval_table, out_path)
}

# Combine and export model evaluation statistics for all models
combine_model_stats <- function(models, periods, out_path) {
  combined_stats <- list()

  for (period in periods) {
    for (model_type in c("base")) { #only the base model not the var for now
      model <- models[[period]][[model_type]]$model

      # Calculate R² values
      r2 <- r2_nakagawa(model)

      # Extract variance components
      variance_components <- as.data.frame(VarCorr(model))
      random_variance <- variance_components$vcov[variance_components$grp == "study_id"]
      residual_variance <- attr(VarCorr(model), "sc")^2

      # Calculate ICC
      icc_val <- random_variance / (random_variance + residual_variance)

      # Append to combined stats
      combined_stats[[paste0(period, "_", model_type)]] <- data.frame(
        Period = period,
        Model_Type = model_type,
        Metric = c("Marginal R²", "Conditional R²", "Intra-class Correlation Coefficient (ICC)"),
        Value = c(round(r2$R2_marginal, 4), round(r2$R2_conditional, 4), round(icc_val, 4))
      )
    }
  }

  # Combine all stats into a single data frame
  combined_stats_df <- do.call(rbind, combined_stats)

  # Export the combined table
  write_csv(combined_stats_df, out_path)
}

# Combine and export stats for alpha diversity models
combine_model_stats(
  models = output$alpha$models,
  periods = c("flare", "treatment"),
  out_path = file.path(tab_dir, "micro", "alpha_model_combined_stats.csv")
)
