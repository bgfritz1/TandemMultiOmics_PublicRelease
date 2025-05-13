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
  
  # 3. Calculate Alpha Diversity ----------

  df_alpha <- estimate_richness(micro_ps, measures = alpha_metrics)

  results$diversity$df_alpha <- df_alpha %>% rownames_to_column("sample")

    # Merge with metadata
  df_alpha_meta <- df_alpha %>%
    rownames_to_column("sample") %>%
    left_join(df_meta %>% rownames_to_column("sample"), by = "sample")

  results$alpha$df_alpha_meta <- df_alpha_meta


  # 4. Calculate Beta Diversity -------------

  beta_div <- as.matrix(vegdist(otu_table(micro_ps) + 0.1, method = "aitchison"))

  results$beta$dist <- beta_div

  # 5. Calculate K-means Clusters ------------

  # Run PCA on the distances
  beta_ord <- cmdscale(beta_div, k = 2, eig = TRUE)

  results$beta$ord <- beta_ord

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
    lmm_alpha <- lmerTest::lmer(Shannon ~ visit + visit:skin_type + (1 | study_id), 
      data = df_alpha_with_clusters %>% filter(study_period == period)
    )

    # Improved model to model variance per patient to account for heteroscedasticity   
    lmm_alpha_var <- nlme::lme(Shannon ~ visit + visit:skin_type,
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



  # Export Results 
  if (!is.null(out_dir)) {
    if (!dir.exists(out_dir)) {
      dir.create(out_dir)
    }
    write_csv(df_basic_stats, file.path(out_dir, "basic_stats.csv"))
    write_csv(results$stats_per_patient, file.path(out_dir, "basic_stats_patients.csv"))
    write_csv(results$alpha$df_alpha_meta, file.path(out_dir, "df_alpha_diversity_inclmeta.csv"))
    write_csv(data.frame(as.matrix(results$beta$dist)) %>% 
      rownames_to_column("sample"), file.path(out_dir, "df_beta_diversity.csv"))
    write_csv(data.frame(results$kmeans), file.path(out_dir, "beta_kmeans.csv"))
    write_rds(results, file.path(out_dir, "analysis.rds"))
  }

  return(results)
}

# Main -------------------------------------------------------------

# Run with all samples 
output <- analyze_microbiome(micro, out_dir = file.path(tab_dir, "micro/"))


# Run only with "optimal" AD participants and controls

optimal_patients <- 
  read_delim(file.path(tab_dir, "tlss", "df_tlss_response.csv")) %>% 
  filter(flare_progression == "optimal") %>% pull(study_id)

control_patients <- grep("R", unique(meta$study_id), value = TRUE)

output_optimal <- analyze_microbiome(
  microViz::ps_filter(micro, study_id %in% c(optimal_patients, control_patients)), 
  out_dir = file.path(tab_dir, "micro_optimal/")
)

#Output the results 
write_rds(output, file.path(tab_dir, "micro", "microbiome_all.rds"))
write_rds(output_optimal, file.path(tab_dir, "micro_optimal", "microbiome_optimal.rds"))
