#------------------------------------------------------------------------------
# Perform analysis for Severity Metrics (EASI, TLSS, ITCH, POEM)
#
#
# Setup -----------------------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))
#------------------------------------------------------------------------------

# Import data 

meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))


# IMPORTANT!!!! 
# The following data are missing for total TLSS:
# study_id = 02 (Visit 9 and 10)
# study_id = 23 (visit 9)
# Action: We will impute using Last Observation 
# Carried Forward

analyze_TLSS <- function(meta, n_clust_tlss = 3, imputeID9and23=FALSE, out_dir = NULL) {
  # Initialize Results 
  results <- list()

  # TLSS -----------------------------------------

  # Make tlss total data set
  df_tlss <- meta %>% 
    filter(skin_type == "LE") %>% 
    mutate(visit = as.numeric(visit)) %>%
    select(study_id, visit, total_tlss) %>% 
    unique()

  results$df_tlss <- df_tlss 

  # Basic statistics by visit ------------------
  results$df_tlss_stats <- df_tlss %>%
    drop_na() %>%
    group_by(visit) %>%
    summarize(
      n = n(),
      mean = mean(total_tlss, na.rm = TRUE),
      median = median(total_tlss, na.rm = TRUE),
      sd = sd(total_tlss, na.rm = TRUE),
      se = sd/sqrt(n),
      min = min(total_tlss, na.rm = TRUE),
      max = max(total_tlss, na.rm = TRUE),
      q25 = quantile(total_tlss, 0.25, na.rm = TRUE),
      q75 = quantile(total_tlss, 0.75, na.rm = TRUE),
      .groups = "drop"
    )

  #Calculate change in TLSS over time for each patient------------
  
  results$df_tlss_change <- df_tlss %>%
    pivot_wider(
      id_cols = study_id,
      names_from = visit,
      values_from = total_tlss,
      names_prefix = "visit_"
    ) %>%
    mutate(
      # Calculate change from visit 1 to 5 (flare period)
      flare_change = visit_5 - visit_1,
      flare_pct_change = (visit_5 - visit_1) / visit_1 * 100,
      # Calculate change from visit 6 to 10 (treatment period)
      treat_change = visit_10 - visit_6,
      treat_pct_change = (visit_10 - visit_6) / visit_6 * 100,
      # Overall change
      total_change = visit_10 - visit_1,
      total_pct_change = (visit_10 - visit_1) / visit_1 * 100
    )

    results$df_tlss_change_noID <- results$df_tlss_change %>% select(!study_id)
  
  # Identify Longitudinal Clusters - Total TLSS ---------------------

  # Cluster patients by TLSS progression pattern
  tlss_wide <- df_tlss %>%
    pivot_wider(
      id_cols = study_id,
      names_from = visit,
      values_from = total_tlss
    )

  if(isTRUE(imputeID9and23)){
  tlss_wide[tlss_wide$study_id == "02", "9"] <- 2
  tlss_wide[tlss_wide$study_id == "02", "10"] <- 2
  tlss_wide[tlss_wide$study_id == "23", "9"] <- 2
  } else {
    tlss_wide <- tlss_wide %>% drop_na()
  }

  results$df_tlss_wide <- tlss_wide 

  tlss_dist <- dist(as.matrix(tlss_wide[,-1]))
  tlss_hclust <- hclust(tlss_dist, method = "ward.D2")

  # Cut into n clusters
  tlss_clusters <- cutree(tlss_hclust, k = n_clust_tlss)
  
  # Add cluster information to the data
  results$df_tlss_clusters <- data.frame(
    study_id = tlss_wide$study_id,
    cluster = as.factor(tlss_clusters)
  )

    # Calculate cluster statistics
  results$df_cluster_stats <- df_tlss %>%
    left_join(results$df_tlss_clusters, by = "study_id") %>%
    group_by(cluster, visit) %>%
    summarize(
      n = n(),
      mean_tlss = mean(total_tlss, na.rm = TRUE),
      median_tlss = median(total_tlss, na.rm = TRUE),
      sd_tlss = sd(total_tlss, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Calculate flare rate as slope of TLSS over visits 1-5
  results$df_flare_rates <- df_tlss %>%
    filter(visit <= 5) %>%
    left_join(results$df_tlss_clusters, by = "study_id") %>%
    group_by(study_id, cluster) %>%
    do(model = lm(total_tlss ~ visit, data = .)) %>%
    mutate(
      flare_rate = coef(model)[2],  # Extract slope
      intercept = coef(model)[1],   # Extract intercept
      r_squared = summary(model)$r.squared
    ) %>%
    select(-model)

  # Summarize flare rates by cluster
  results$df_cluster_flare_rates <- results$df_flare_rates %>%
    group_by(cluster) %>%
    summarize(
      mean_rate = mean(flare_rate, na.rm = TRUE),
      median_rate = median(flare_rate, na.rm = TRUE),
      sd_rate = sd(flare_rate, na.rm = TRUE),
      n = n(),
      .groups = "drop"
    )

  # Create TLSS response categories
  results$df_tlss_response <- tlss_wide %>%
    mutate(
      # Categorize initial severity (visit 1)
      initial_severity = case_when(
        `1` < 4 ~ "mild",
        `1` < 9 ~ "moderate",
        TRUE ~ "severe"
      ),
      # Categorize max flare severity (visit 5)
      max_severity = case_when(
        `5` < 4 ~ "mild",
        `5` < 9 ~ "moderate",
        TRUE ~ "severe"
      ),
      #Categorize flare progression
      flare_progression = case_when(
        initial_severity == "mild" &
          max_severity %in% c("moderate", "severe") ~ "Optimal",
        initial_severity %in% c("moderate", "severe") &
          max_severity == "severe" ~ "Early-onset",
        (initial_severity == "mild" & max_severity == "mild") |
        (initial_severity == "moderate" & max_severity == "moderate") ~ "Low"
      ),
      # Categorize treatment response (visit 10 vs visit 6)
      treatment_response = case_when(
        `10` <= 3  ~ "good_response",
        `10` > 3 ~ "poor_response",
      )
    )
  
  results$df_tlss_response_noID <- results$df_tlss_response %>% select(!study_id)

  if (!is.null(out_dir)) {
    if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
    #Export tlss results
    lapply(names(results), function(x) {
      write_csv(results[[x]], 
      file.path(out_dir, paste0(x, ".csv")))
    })
    #Export the rds
     write_rds(results, file.path(out_dir, "tlss.rds"))
  }

  return(results)
}


analyze_EASI <- function(meta){
 #pull the easi data from the metadata 
 easi_all <- get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "easi")
 easi_regions <- get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "easi_region")
 easi_total <- get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "easi_total")

}

#Main -------------------------------------------------------------

tlss_results <- analyze_TLSS(meta, imputeID9and23 = TRUE, out_dir = file.path(tab_dir, "tlss"))


# Also add POEM and Itch analysis 

itch <- read_delim(file.path(tab_dir, "01_df_itch.csv"))
poem <- read_delim(file.path(tab_dir, "01_df_poem.csv"))

# poem
poem_ttest <- t.test(poem$`01`, poem$`10`, paired = T)

# itch - quick lmer models 

itch <- read_delim(file.path(tab_dir, "01_df_itch.csv")) %>% 
  pivot_longer(!study_id, names_sep = "_", names_to = c(NA, "visit"), values_to = "itch_score") %>% 
  mutate(
    visit = as.numeric(visit),
    study_period = case_when(
      visit <= 5 ~ "flare", 
      visit > 5 ~ "treatment"
    ), 
    visit_rel = case_when(
      study_period == "flare" ~ visit - 1, 
      study_period == "treatment" ~ visit - 6, 
    )
  )

#Models
lm1 <- lmerTest::lmer(itch_score ~ visit_rel + (1|study_id), itch %>% filter(study_period == "flare"))
lm2 <- lmerTest::lmer(itch_score ~ visit_rel + (1|study_id), itch %>% filter(study_period == "treatment"))

# POEM: paired t-test summary
poem_res <- broom::tidy(poem_ttest)
readr::write_csv(poem_res, file.path(tab_dir, "tlss", "poem_ttest.csv"))

# ITCH: model fixed-effect summaries and full models as RDS
lm1_fixed <- broom.mixed::tidy(lm1, effects = "fixed", conf.int = TRUE)
lm2_fixed <- broom.mixed::tidy(lm2, effects = "fixed", conf.int = TRUE)

readr::write_csv(lm1_fixed, file.path(tab_dir, "tlss", "itch_flare_lmer_fixed.csv"))
readr::write_csv(lm2_fixed, file.path(tab_dir, "tlss", "itch_treat_lmer_fixed.csv"))
