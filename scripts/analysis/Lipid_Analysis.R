#------------------------------------------------------------------------------
# Analyze Lipid Compositions
#
#
# Setup -----------------------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))
#------------------------------------------------------------------------------

lipid <- read_delim(file.path(tab_dir, "01_lipid_preprocessed.csv"))
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))

if (!is.null(file.path(tab_dir, "lipid"))) {
  if (!dir.exists(file.path(tab_dir, "lipid"))) {
    dir.create(file.path(tab_dir, "lipid"))
  }
}

if (!is.null(file.path(fig_dir, "lipid"))) {
  if (!dir.exists(file.path(fig_dir, "lipid"))) {
    dir.create(file.path(fig_dir, "lipid"))
  }
}

#-----MOVE TO CONFIG 

# Function to extract model summaries
extract_model_summary <- function(model, lipid_name) {
  summary_data <- summary(model)
  fixed_effects <- broom.mixed::tidy(model, effects = "fixed")
  
  # Extract variance of random effects
  random_effects <- broom.mixed::tidy(model, effects = "ran_pars")

  # Combine fixed effects with lipid name
  fixed_effects <- fixed_effects %>%
    mutate(lipid_group = lipid_name) %>%
    select(lipid_group, term, estimate, std.error, statistic, p.value)
  
  list(fixed_effects = fixed_effects, random_effects = random_effects)
}


# Import and format data -------------------------

# Make lipid data long 
lipid_long <- lipid %>%
  pivot_longer(-feature, names_to = "sample", values_to = "concentration") %>% 
  mutate(lipid_group = str_extract(feature, "^[A-z]+")) %>% #Extract from feature name
  left_join(meta, by = c("sample")) 

# Basic Lipid Stats ---------------------------------------

# Total lipids 
df_lipid_total <- 
  lipid_long %>% 
    group_by(sample) %>% 
    summarize(total_nmol = sum(concentration/1000)) %>% 
    left_join(meta, by = "sample") 

write_delim(df_lipid_total, file.path(tab_dir, "lipid", "df_lipid_total.csv"))

# Lipid Groups 
df_lipid_groups <-   
  lipid_long %>% 
  group_by(sample, lipid_group) %>% 
  summarize(group_nmol = sum(concentration)) %>% 
  mutate(total_nmol = sum(group_nmol),
         abund_prcnt = (group_nmol / total_nmol) * 100) %>% 
  left_join(meta, by = "sample") %>% 
  mutate(visit = as.numeric(visit),
  study_id = as.factor(study_id))  %>% 
  ungroup()

# Total abundance of top lipids (Chol, TAG, DAG, CE)
top_lipid_stats <- 
df_lipid_groups %>%
  group_by(sample) %>% 
  filter(lipid_group %in% c("Chol", "TAG", "DAG", "CE")) %>%
  summarize(sum = sum(abund_prcnt)) %>% 
  summarize(
    mean = mean(sum),
    sd = sd(sum)
    )

write_delim(top_lipid_stats, file.path(tab_dir, "lipid", "df_top_lipid_stats.csv"))

# Calculate paired difference in total lipids per day
df_total_lipid_daily_mean <- 
  df_lipid_total %>% 
    group_by(visit, skin_type) %>% 
    summarize(
      mean_nmol = mean(total_nmol),
      sd_nmol = sd(total_nmol)
    ) %>% 
    pivot_wider(names_from = skin_type, values_from = c(mean_nmol, sd_nmol))

df_paired_totallipid_diff <- 
  df_lipid_total %>% 
    mutate(total_nmol = total_nmol) %>%
    pivot_wider(id_cols = c(study_id, visit), names_from = skin_type, values_from = total_nmol) %>% 
    select(study_id, visit, LE, NL) %>%
    mutate(diff_LEminusNL = LE - NL) %>%
    na.omit() %>% #Remove study_ids if LE or NL is missing
    group_by(visit) %>%
    summarize(
      mean_diff_LEvsNL = mean(diff_LEminusNL),
      sd_diff_LEvsNL = sd(diff_LEminusNL),
      ttest = list(t.test(diff_LEminusNL, alternative = "greater")),
      p_value = ttest[[1]]$p.value,
      t_stat = ttest[[1]]$statistic
    ) %>%
    select(-ttest) %>% 
    left_join(df_total_lipid_daily_mean, by = "visit")
  
write_delim(df_paired_totallipid_diff, file.path(tab_dir, "lipid", "df_paired_visit_ttest.csv"))

# Does total nmol of lipids change over time? -------------------------------------------------

# Define models and corresponding filters
models <- tibble(
  model_name = c("Flare", "Treatment", "Treatment_LE", "Treatment_NL"),
  formula = list(
    log2(total_nmol) ~ visit_rel * skin_type + (1|study_id),
    log2(total_nmol) ~ visit_rel * skin_type + (1|study_id),
    log2(total_nmol) ~ visit_rel + (1|study_id),
    log2(total_nmol) ~ visit_rel + (1|study_id)
  ),
  data = list(
    df_lipid_total %>% filter(skin_type != "SK", study_period == "flare"),
    df_lipid_total %>% filter(skin_type != "SK", study_period == "treatment"),
    df_lipid_total %>% filter(skin_type == "LE", study_period == "treatment"),
    df_lipid_total %>% filter(skin_type == "NL", study_period == "treatment")
  )
)

# Fit models using map
models <- models %>%
  mutate(model = map2(formula, data, ~lmerTest::lmer(.x, data = .y))) %>%
  mutate(results = map(model, broom.mixed::tidy))  # Extract summary results

# Extract and format results
df_total_lipid_res <- models %>%
  unnest(results) %>%
  filter(effect == "fixed") %>%  # Keep only fixed effects
  select(model_name, term, estimate, std.error, statistic, p.value) %>%
  mutate(
    significance = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      p.value < 0.1   ~ ".",
      TRUE ~ ""
    )
  )

write_delim(df_total_lipid_res, file.path(tab_dir, "lipid", "df_total_lipid_models.csv"))
# Check the residuals 

# par(mfrow = c(2,2), mar = c(3, 3, 2, 1)) 
# lapply(models$model, function(x) {
#   qqnorm(residuals(x), main = deparse(substitute(x)))
#   qqline(residuals(x), col = "red")
# })

#Looks alright normal 

# Examining Lipid Compositions ------------------------------------------------------------------

minimum_nmol <- 0 #Models are skewed due to low concentration samples. They look more normal by filtering >30 nmol

# Initialize lists to store models and results separately
lipid_group_models <- list()
lipid_group_results <- list()

for (lipid_name in unique(df_lipid_groups$lipid_group)) {
  data_subset <- subset(df_lipid_groups, lipid_group == lipid_name & group_nmol > minimum_nmol)
  
  models <- tibble(
    model_name = c("Flare", "Treatment", "Treatment_LE", "Treatment_NL"),
    formula = list(
      log2(group_nmol) ~ visit_rel * skin_type + (1|study_id),
      log2(group_nmol) ~ visit_rel * skin_type + (1|study_id),
      log2(group_nmol) ~ visit_rel + (1|study_id),
      log2(group_nmol) ~ visit_rel + (1|study_id)
    ),
    data = list(
      data_subset %>% filter(skin_type != "SK", study_period == "flare"),
      data_subset %>% filter(skin_type != "SK", study_period == "treatment"),
      data_subset %>% filter(skin_type == "LE", study_period == "treatment"),
      data_subset %>% filter(skin_type == "NL", study_period == "treatment")
    )
  )
  
  # Fit models
  models <- models %>%
    mutate(model = map2(formula, data, ~lmerTest::lmer(.x, data = .y)))
  
  # Store models separately
  lipid_group_models[[lipid_name]] <- models %>% select(model_name, model)
  
  # Extract and store results separately
  results <- models %>%
    mutate(results = map(model, broom.mixed::tidy, conf.int = TRUE)) %>%
    unnest(results) %>%
    filter(effect == "fixed") %>%  # Keep only fixed effects
    select(model_name, term, estimate, std.error, statistic, p.value) %>%
    mutate(
      significance = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01  ~ "**",
        p.value < 0.05  ~ "*",
        p.value < 0.1   ~ ".",
        TRUE ~ ""
      )
    )
  
  lipid_group_results[[lipid_name]] <- results
}


names(lipid_group_models) <- unique(df_lipid_groups$lipid_group)

# I would like to make a graph showing the back-transformed prediction (maybe for the fixed effects?) 
# based on the model something like below??

 
# Potentially useful plots ----------------------------------------------------------------------

# Total lipid by groups ---

plt_lipid_groups <- 
  ggplot(df_lipid_groups, aes(x = fct_reorder(lipid_group, dplyr::desc(abund_prcnt)), y = abund_prcnt))+
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.08, alpha = 0.05)

ggsave(file.path(fig_dir, "lipid",  "plt_lipid_groups.png"), plt_lipid_groups , width = 8, height = 8, units = "in", bg = "white")

# Total Lipid Over Time ---

plot_total_lipid_longit <- 
  ggplot(df_lipid_total %>% mutate(facet_group = ifelse(skin_type == "SK", "SK", "LE & NL")), 
         aes(x = as.character(visit), 
             y = log2(total_nmol), 
             group = interaction(study_id, skin_type), 
             color = skin_type)) +
  geom_boxplot(aes(group = interaction(visit, skin_type)), 
               alpha = 0.5, width = 0.5, outlier.shape = NA) +  # Add boxplots
  geom_point(alpha = 0.2, position = position_jitter(width = 0.2)) +  # Jitter points
  geom_line(alpha = 0.2) +
  geom_smooth(data = subset(df_lipid_total, skin_type != "SK"), 
              aes(group = skin_type), 
              method = "loess", se = TRUE) + 
  facet_grid(cols = vars(facet_group), scales = "free_x", space = "free") +  # Facet only SK separately
  theme_minimal()
  
ggsave(file.path(fig_dir, "lipid",  "plt_lipid_longitudinal.png"), plot_total_lipid_longit, width = 10, height = 4, units = "in", bg = "white")


# Lipid Groups over time --- LE vs NL 

test <- 
df_lipid_groups %>% 
  filter(!skin_type == "SK") %>%
  ggplot(aes(x = as.factor(visit), y = log2(group_nmol), color = skin_type))+
    geom_point(position = position_jitterdodge(jitter.width = 0.05), alpha = 0.5, size = 2)+
    #geom_line(aes(group = interaction(study_id, skin_type), alpha = 0.1))+
    facet_grid(rows = vars(lipid_group), cols = vars(study_period), scales = "free")+
    geom_smooth(aes(group = skin_type))

ggsave(file.path(fig_dir, "lipid",  "plt_groups_vs_time.png"), test, width = 8, height = 16, units = "in", bg = "white")


# Lipid Groups over by group --- L2FC LE-NL per patient 
list_plt_lipid_groups <- lapply(unique(df_lipid_groups$lipid_group), function(lipid_name) {
 #Make the plot 
  plt_lipid <- 
  df_lipid_groups %>% 
    ungroup() %>% 
    filter(skin_type != "SK" & lipid_group == lipid_name) %>% 
    select(lipid_group, study_id, study_period, visit, skin_type, group_nmol) %>% 
    pivot_wider(names_from = skin_type, values_from = group_nmol) %>% 
    mutate(diff = log2(LE) - log2(NL)) %>% 
    ggplot(aes(x = as.factor(visit), y = diff)) + 
      geom_point(position = position_jitter(width = 0.05))+
      facet_grid(cols = vars(study_period), rows = vars(lipid_group), scales = "free")+
      geom_line(aes(group = study_id), alpha = 0.1)+
      geom_hline(yintercept = 0, linetype = "dashed")+
      geom_smooth(aes(group = 1), color = "red")
  #Export single plot file 
  plt_path <- file.path(fig_dir, "lipid", paste0("plt_", lipid_name, "_diff_longit.png"))
  ggsave(plt_path, plt_lipid, width = 8, height = 4, units ="in")
  #Return plot for later 
  return(plt_lipid)
})