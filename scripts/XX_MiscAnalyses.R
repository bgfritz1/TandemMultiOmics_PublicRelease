## ---------------------------------------
##
## Script name: XX_MiscAnalyses.R
##
## Purpose of script: 
## This script contains some miscellaneous analyses
## that I eventually will need to organize into seperate
## scripts or combine with other existing 
##
## Author: Blaine Fritz
##
## Date Created: 2023-11-28
##
## Email: bgfritz@sund.ku.dk
##
##  ----------------------------------------------------------------------------
##
## Notes:
##   
##
##  ----------------------------------------------------------------------------

# Setup ------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

#------------------------------------------------------------------------------
# Model TLSS over time
#------------------------------------------------------------------------------ 

# Import Severity Results 
res_tlss <- read_delim(file.path(tab_dir, "01_df_tlss_total.csv"))

# Convert to long format
tlss_long <- res_tlss %>%
  pivot_longer(
    cols = starts_with("tlss_total_"),  # Select all columns starting with tlss_total_
    names_to = "visit",             # Name for the new time column
    names_prefix = "tlss_total_",       # Remove this prefix in the new time column
    values_to = "tlss"                  # Name for the new TLSS value column
  ) %>%
  mutate(visit = as.numeric(visit))

# Extract some stats 
df_tlss_stats <- tlss_long %>% 
  drop_na() %>% 
  group_by(visit) %>% 
  reframe(mean = mean(tlss), sd = sd(tlss), se = sd(tlss)/sqrt(n()))

tlss_models <- list(
  flare = lme4::lmer(tlss ~ visit + (1 | study_id), data = tlss_long %>% filter(visit <= 5)),
  treat = lme4::lmer(tlss ~ visit + (1 | study_id), data = tlss_long %>% filter(visit >= 5))
)

# Summarize
tlss_model_summary <- 
  tlss_models %>%
  map_dfr(~ broom.mixed::tidy(.x) %>% mutate(model = deparse(substitute(.x))), .id = "model_id") %>%
  mutate(model = case_when(
    model_id == "flare" ~ "lm_flare",
    model_id == "treat" ~ "lm_treat"
  ))

# Export 
write_csv(tlss_model_summary, file.path(tab_dir, "XX_df_tlss_model_summary.csv"))

# #Evaluate Model Fits 
# plotModelFit <- function(model){
#   par(mfrow = c(1,2))
#   #Model Residuals
#   qqnorm(residuals(model))
#   #Random Effects
#   ran_eff <- lme4::ranef(model)
#   qqnorm(ran_eff$study_id[[1]], main = "Random Intercepts Q-Q Plot")
# }

# plotModelFit(lm_tlss_flare)
# plotModelFit(lm_tlss_treat)

# # Plot random effects
# ranef_model <- lme4::ranef(model2)
# qqnorm(ranef_model$study_id[[1]], main = "Random Intercepts Q-Q Plot")
# qqline(ranef_model$study_id[[1]], col = "red")


#------------------------------------------------------------------------------
# Model TLSS over time
#------------------------------------------------------------------------------ 

# 1. Describe the fundamentals of the community composition
#     - Alpha Diversity 
#     - Beta Diversity 
#     - Most abundant species (Most commonly abundant)

#2. Describe the longituindal changes per patients
#   - Does the alpha diversity and beta diversity change over time?
#      - Use Time 1 as reference
#   - Do in


#ASV_name

df_asv_names <- data.frame(tax_table(micro)) %>%
  rownames_to_column("taxa") %>% 
  mutate(bac_name = case_when(
    !is.na(Species) ~ file.path(Genus, " ", Species, "(", taxa, ")"),
    !is.na(Genus) & is.na(Species) ~ file.path(Genus, " spp.", "(", taxa, ")"), 
    TRUE ~ "No Genus Assigned"
  )) %>% 
  select(taxa, Genus, bac_name)

# Define a color scale for the microbiome taxa 
palette_micro <- fantaxtic::taxon_colours(micro,
                                          tax_level = "Genus", 
                                          merged_clr = "#131212",
                                          palette = c("Staphylococcaceae" ="orange"))

#Make a "relative" visit column relative to the start of the study period
meta <- meta %>% 
  mutate(visit_rel = as.numeric(visit)) %>% 
  mutate(visit_rel = case_when(
    visit_rel > 5 ~ visit_rel - 5,
    TRUE ~ visit_rel)
  )

# Divide the controls into AD and non-AD
meta <- meta %>% 
  mutate(study_period = case_when(
    grepl("R", study_id) ~ "control_nonAD",
    skin_type == "NS" ~"control_AD",
    TRUE ~ study_period
  ))

# Add metadata as sample_data 
sample_data(micro) <- meta %>%
  filter(sample %in% sample_names(micro)) %>% 
  column_to_rownames("sample")

#Check that the names match
if(!all(rownames(otu_table(micro)) == rownames(sample_data(micro)))){
  stop("ERROR!: Rownames of otu table and sample data don't match")
}

#Functions 

basic_micro_analysis <- function(ps){

  # Relative Abundance 
  ps_relabund <- otu_table(transform_sample_counts(ps, function(x) x / sum(x)))

  # Cumulative Abundance 
  ps_cumabund <- as.data.frame(ps_relabund) %>% 
    rownames_to_column("sample") %>% 
    pivot_longer(!sample, names_to = "taxa", values_to = "relabund") %>% 
    group_by(sample) %>% 
    arrange(sample, desc(relabund)) %>% 
    mutate(cumsum = cumsum(relabund))

  # Alpha Diversity -----
  ps_alpha <- estimate_richness(ps, measures = c("Observed", "Shannon", "Simpson"))

  # Alpha Diversity over time plot -----
  plt_alpha <- 
    ps_alpha %>%
      rownames_to_column("sample") %>%
      pivot_longer(cols = !sample, names_to = "measure", values_to = "value") %>% 
      left_join(meta, by = "sample") %>% 
    #mutate(jittered_visit = as.numeric(visit) + runif(n(), min = -0.1, max = 0.1)) %>%  # Add jitter explicitly
        #Below is the ggplot 
    ggplot(aes(x = visit, y = value)) +
    #geom_boxplot(outlier.shape = NA) +  # Boxplot without jitter
    facet_wrap(~measure + skin_type, scales = "free_y") +
    geom_point(alpha = 0.5, position = position_jitter(width = 0.1)) +  # Use jittered_visit for points
    geom_line(aes(group = study_id), alpha = 0.2)

  # Beta Diversity ---- 
  ps_dist <- vegdist(ps_relabund, method = "bray")

  ps_bdiv <- 
    adonis2(ps_dist ~ visit_rel * skin_type * study_period, 
            data = data.frame(sample_data(ps)),
            method = "bray",
            permutations = 999,
#            strata = "study_id",
            by = "terms")

  # Ordination Plot 
  ps_ord <- ordinate(ps, method = "PCoA", distance = "bray")
  plt_ord <- plot_ordination(ps, ps_ord, type="split", 
                             color="Genus", shape="skin_type", title="split") +
             theme(legend.position = "none")

  out <- list(
  relabund = ps_relabund,
  cumabund = ps_cumabund,
  alpha = ps_alpha,
  #alpha_plt = plt_alpha,
  beta = ps_bdiv,
  beta_dist = ps_dist,
  beta_plt = plt_ord
  )
  return(out)
}

# Basic Microbiome Analysis/Stats  -----------------------------------------------------------

#Glom at Genus level 
micro_genus <- tax_glom(micro, "Genus")
# Run all analysis 
res_all <- basic_micro_analysis(micro_genus)