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
# Read in required data 
#-------------------------------------------------------------------------------

#Metadata 
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))

#TLSS 
res_tlss <- read_delim(file.path(tab_dir, "01_df_tlss_total.csv"))

#Microbiome
micro <- readRDS(file.path(tab_dir, "01_microbiome_preprocessed.rds"))

#------------------------------------------------------------------------------
# Model TLSS over time
#------------------------------------------------------------------------------ 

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
write_csv(df_tlss_stats, file.path(tab_dir, "XX_df_tlss_stats.csv"))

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
# Microbiome Analysis 
#------------------------------------------------------------------------------ 

# 1. Describe the fundamentals of the community composition
#     - Alpha Diversity 
#     - Beta Diversity 
#     - Most abundant species (Most commonly abundant)

#2. Describe the longituindal changes per patients
#   - Does the alpha diversity and beta diversity change over time?
#      - Use Time 1 as reference
#   - Do in


#Import Data 

micro <- readRDS(file.path(tab_dir, "01_microbiome_preprocessed.rds"))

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

# ALpha Diversity ----------------------------------------------------------------------------

#Alpha diversity metrics
alpha_metrics <- c("Observed", "Shannon", "Simpson")

# Make data set for all alpha div values including metadata
df_alpha <- 
  res_all$alpha %>% 
    rownames_to_column("sample") %>%
    left_join(meta, by = "sample") %>% 
    filter(study_period %in% c("flare", "treatment")) %>%
    pivot_longer(all_of(alpha_metrics), names_to = "metric", values_to = "value") 


# Fit linear, mixed effects models for each alpha_diversity measure

# Create models
alpha_models_lmer <- lapply(alpha_metrics, function(x) {
  model <- lmerTest::lmer(
    formula = value ~ skin_type + visit_rel + study_period + 
              visit_rel * study_period + visit_rel * skin_type + 
              (1 + visit_rel | study_id),
    data = df_alpha %>% filter(metric == !!x & skin_type %in% c("LE", "NL"))
  )
})

# Set names
names(alpha_models_lmer) <- alpha_metrics

# Get summaries
alpha_models_summary <- lapply(alpha_models_lmer, summary)

# Extract coefficients and create a data frame
alpha_models_coefmat <- lapply(alpha_models_lmer, function(model) {
    df = lmerTest:::get_coefmat(model) %>%
    data.frame() %>%  
    rownames_to_column("covariate")
}) %>% 
  bind_rows(.id = "alpha_measure") 

# Write out Alpha Diversity Results 
write_rds(alpha_models_lmer, file.path(tab_dir, "micro_alpha_models.rds"))
write_csv(data.frame(res_all[["relabund"]]), file.path(tab_dir, "micro_relabund_glomGenus.csv"))
write_csv(res_all[["cumabund"]], file.path(tab_dir, "micro_cumabund_glomGenus.csv"))
write_csv(data.frame(res_all[["alpha"]]), file.path(tab_dir, "micro_alpha_glomGenus.csv"))
write_csv(alpha_models_coefmat, file.path(tab_dir, "micro_alphadiv_modelcoefs.csv"))
write_csv(data.frame(res_all[["beta_dist"]]), file.path(tab_dir, "micro_betaBray_glomGenus.csv"))


#------------------------------------------------------------
# Beta Diversity Analysis -----------------------------------
#------------------------------------------------------------

# Subset the data to exclude controls  
ps <- micro_genus
ps_ad <- subset_samples(ps, skin_type %in% c("LE","NL"))

# Relative Abundance 
ps_ad_relabund <- otu_table(transform_sample_counts(ps_ad, function(x) x / sum(x)))

# Ordinate 

ps_ad_ord <- ordinate(ps_ad_relabund, method = "PCoA", distance = "bray")

#Get K-means of ordination 
optimal_clust <- factoextra::fviz_nbclust(ps_ad_ord$vectors[,1:2], kmeans, method = "wss", k.max = 8)
#k = 3 is optimal 
kmeans_clust <- kmeans(ps_ad_ord$vectors[,1:2], centers = 3)

# Add Kmeans to metadata 
#Sanity check 
all(row.names(ps_ad_relabund) == names(kmeans_clust$cluster))


# Plots -------------------------------------- 
plot_basic_pcoa <- function(ord, phylo, col_var = NULL){
  meta <- sample_data(phylo)

  plt_data <- data.frame(ord$vectors) %>%
    rownames_to_column("sample") %>% 
    left_join(data.frame(meta) %>% 
                rownames_to_column("sample"),
              by = "sample")

  plt_pcoa <- 
    ggplot(plt_data, aes(x = Axis.1, y = Axis.2, color = !!rlang::sym(col_var))) +
      geom_point()
  
  return(plt_pcoa)
}
 
# Before plotting, add top species abund and kmeans to metadata 
top_taxa <- c("ASV1", "ASV2", "ASV4", "ASV5", "ASV11") 

df_kmeans <- data.frame( 
  "sample" = names(kmeans_clust$cluster),
  "kmeans_clust" = as.character(kmeans_clust$cluster))

write_csv(df_kmeans, file.path(tab_dir, "df_micro_kmeans.csv"))

sample_data(ps_ad) <- 
  data.frame(sample_data(ps_ad)) %>% 
    rownames_to_column("sample") %>% 
    left_join(df_kmeans, by = "sample") %>%
    left_join(res_all$cumabund %>% 
      filter(taxa %in% top_taxa) %>%
      pivot_wider(id_cols = "sample", names_from = "taxa", values_from = "relabund"),
      by = "sample"
    ) %>% 
    column_to_rownames("sample")

# Plot ordinations 
ord_vars <- c("study_period", "skin_type", "kmeans_clust", "total_tlss", top_taxa)

# List of PCOA plots
list_plt_pcoa <- 
  lapply(ord_vars, function(x){
    out <- plot_basic_pcoa(ps_ad_ord, ps_ad, col_var = x) +
    theme_minimal()+
    theme(legend.position = "bottom")
    return(out)
  })

names(list_plt_pcoa) <- ord_vars

#fix the colors 
for(name in names(list_plt_pcoa)){
  if(name %in% top_taxa){
    list_plt_pcoa[[name]] <- list_plt_pcoa[[name]] +
      scale_color_viridis_c()
  }
}

# Add kmeans plot to the list 
list_plt_pcoa[["optimal_clust"]] <- optimal_clust

#Create plot title 
plt_title <- ggdraw()+
  draw_label("Microbiome Composition (Beta Diversity): PCoA Analysis")

# Make main plot 

plt_pcoas <- cowplot::plot_grid(
  plt_title, #title
  cowplot::plot_grid( #main cowplot
    plotlist = list_plt_pcoa[
      c("study_period",
      "skin_type",
      "kmeans_clust",
      "ASV1",
      "ASV2",
      "optimal_clust"
    )],
    ncol = 3 
  ),
  ncol = 1,
  rel_heights = c(0.1, 0.9)
)

#Plot everything
png(file.path(fig_dir, "plt_pcoas.png"), height = 6, width = 10, units = "in", res = 300)
plt_pcoas
dev.off()


#Cluster Flow Diagram --------------------------------------------------------------

# Create a plot showing changes over time
library(ggalluvial)

pltlist_flows <- lapply(c("LE", "NL"), function(x){
  #format input data 
  flow_data <- data.frame(sample_data(ps_ad)) %>%
    filter(skin_type == x) %>% 
    mutate(visit = factor(visit, levels = sort(unique(visit))),  # Ensure visits are ordered
           kmeans_clust = factor(kmeans_clust))  #

  # Make the alluvial/flow plot
plt_flow <- 
  ggplot(flow_data,
         aes(x = visit, stratum = kmeans_clust, alluvium = study_id, y = 1)) +
    geom_flow(aes(fill = kmeans_clust), alpha = 0.8, curve_type = "xspline") +
    geom_stratum(width = 0.2, fill = "gray", color = "black") +
    theme_minimal() +
    labs(title = file.path("Patient Cluster Transitions Over Time: ", x),
         x = "Visit",
         y = "Patient ID",
         fill = "Cluster") +
    geom_vline(xintercept = 5.5, linetype = "dashed")+
    annotate("text", x = 6.1, y = 41, label = "Treatment Period", angle = 0, vjust = 0, size = 2.5) +
    theme(axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          panel.grid.major.y = element_blank(),
          plot.title = element_text(hjust = 0.5))
})

names(pltlist_flows) <- c("LE", "NL")

png(file.path(fig_dir, "plt_cluster_flows.png"), 
    width = 8, 
    height = 8, 
    units = "in",
    res = 300
)

cowplot::plot_grid(plotlist = pltlist_flows, ncol = 1)

dev.off()

############################
### Code to Make Figure 2   #
############################

# Individual plots 

# Alpha Diversity Lmer Model Effect Sizes-------------------------------------------- 


# Plot the effect sizes 

plotlist_alpha_effectsize <- lapply(alpha_metrics, function(x){
  mod <- alpha_models_lmer[[x]]
  sjPlot::plot_model(mod, coord.flip = TRUE, show.values = TRUE, value.offset = 0.3)+
    geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5, color = "grey50")+
    labs(title = file.path("Mixed-Effects Model: Alpha Diversity (", x, ")"),
         x = "Effect Estimate",
         y = "Covariate")
})

names(plotlist_alpha_effectsize) <- alpha_metrics

# Fix Y axis for Simpson
plotlist_alpha_effectsize[["Simpson"]] <- plotlist_alpha_effectsize[["Simpson"]] +
  ylim(-0.2, 0.2)

plt_alpha_effectsize <- 
  cowplot::plot_grid(plotlist = plotlist_alpha_effectsize,
                     ncol = 1, nrow = 3)

png(file.path(fig_dir, "plt_alpha_effectsize.png"), width = 8, height = 8, units = "in", res = 300)
plt_alpha_effectsize
dev.off()


# Alpha Diversity By Participant -------------------------------------------- 

#Alpha diversity during flare 
df_alpha_div<-
res_all$alpha %>% 
  rownames_to_column("sample") %>% 
  pivot_longer(!sample, names_to = "metric", values_to = "value") %>% 
  left_join(meta, by = "sample") %>% 
  mutate(metric_period = file.path(metric, study_period))
# Loop and create the plots

plts_alpha_div <- 
lapply(unique(df_alpha_div$metric_period), function(x){
    df_alpha_div %>%
      filter(metric_period == x) %>% 
      ggplot()+
      geom_boxplot(aes(x = fct_reorder(study_id, value, median), y = value, color = skin_type),
                   position = position_dodge())+
      labs(title = x,
           x = "Study Participant",
           y = "Diversity")+
      theme(axis.text.x = element_blank())
})

names(plts_alpha_div) <- unique(df_alpha_div$metric_period)

png(file.path(fig_dir, "plt_alpha_div.png"), height = 10, width = 8, res = 300, units = "in")
cowplot::plot_grid(plotlist = plts_alpha_div, ncol = 2)
dev.off()


# Most commonly identified Taxa by Day - Median Abundance ----------------------------------------

top_taxa <- c("ASV2","ASV5", "ASV1", "ASV11", "ASV4")

df_common_taxa <- res_all$cumabund %>% 
  left_join(meta, by = "sample") %>%
  group_by(sample) %>% 
  slice_max(relabund, n = 5) %>%
  group_by(study_id, skin_type, study_period, taxa) %>%
  summarize(mean_relabund = mean(relabund), .groups = "drop") %>%
  group_by(study_period, skin_type, taxa) %>%
  summarize("n_patients" = n_distinct(study_id),
            "mean_relabund" = mean(mean_relabund),
            "sd_relabund" = sd(mean_relabund)) %>% 
  group_by(study_period, skin_type) %>% 
  slice_max(n_patients, n = 5)

df_common_taxa_visit <- res_all$cumabund %>% 
  filter(taxa %in% top_taxa) %>% 
  left_join(meta, by = "sample") %>%
  group_by(skin_type, taxa, visit) %>%
  summarize(mean_relabund = median(relabund), .groups = "drop")

plt_top_taxa_longit<-
ggplot(df_common_taxa_visit %>% filter(skin_type %in% c("LE", "NL")),
       aes(
        x = visit, 
        y = mean_relabund, 
        color = taxa,
        group = taxa
       ))+
  geom_line() +
  labs(
    x = "Visit",
    y = "Median Relative Abundance",
    title = "Longituindal Relative Abundance of Top-5 prevalent taxa"
  )+
  facet_wrap(~skin_type, ncol = 2)

png(file.path(fig_dir, "plt_top_taxa_longit.png"), width = 8, height = 6, units = "in", res = 300)
plt_top_taxa_longit
dev.off()

# Top Prevalent Species --------------------------------------------------------------

plt_top_prevalence <- 
  ggplot(df_common_taxa, aes(x=fct_reorder(taxa, mean_relabund), y = n_patients, fill = mean_relabund))+
    geom_col()+
    facet_wrap(~study_period+skin_type, scales = "free_x", nrow = 2) + 
    scale_fill_viridis_c() + 
    labs(x = "Taxa",
         y = "Number of Participants",
         title = "Prevalence and Abundance of Top Taxa",
         caption = "NOTE: Mean_relabund is the mean of the mean per patient (except for NS and SK)") +
    theme(legend.position = "bottom", 
          axis.text.x = element_text(angle = 45, hjust = 1))+
    
png(file.path(fig_dir, "plt_top_prevalence.png"), width = 11, height = 8, res = 300, units = "in")
plt_top_prevalence
dev.off()

# Composition Barplot - Genus ---------------------------------------------------

# Define an overall color scheme  
palette_micro <- fantaxtic::taxon_colours(micro_genus,
                                          tax_level = "Family", 
                                          merged_label = "Other", 
                                          merged_clr = "grey90",
                                          palette = c("Staphylococcaceae" ="orange",
                                                       "Propionibacteriaceae" = "purple"))

# Get the top 10 taxa for each patient, study_period, and skin type 
top_genus_median <- fantaxtic::top_taxa(micro_genus,
                                 n_taxa = 20,
                                 grouping = c("skin_type", "visit"),
                                 FUN = median)

plt_summary_taxbars <- ggnested::ggnested(top_genus_median$top_taxa %>% filter(skin_type %in% c("LE", "NL")), 
                        aes(main_group = Family, 
                            sub_group = Genus,
                            x = visit, 
                            y = abundance),
                            main_palette = palette_micro) +
  geom_col(position = position_fill())+
  facet_wrap(~skin_type, ncol = 2)

png(file.path(fig_dir, "plt_summary_taxbars.png"), width = 10, height = 5, units = "in", res = 300)
plt_summary_taxbars
dev.off()



# Combine all into Main Figure 2 plot ---------------------------------------------

lay <- rbind(c(1,2,3,4), 
             c(6,6,7,7), 
             c(5,5,5,5))

margin <- theme(plot.margin = unit(c(0.5,0.5,0.5,0.5,0.5,0.5), "cm"))

g <- list(
    plts_alpha_div[["Shannon/flare"]] +
        labs(title = "")+
        theme(
            legend.position.inside = c(.85, .2),
            legend.justification = c("right", "top"),
            legend.box.background =  element_rect(color="white"),
        ),
    plts_alpha_div[["Simpson/flare"]] +
        labs(title = "")+
        theme(
            legend.position.inside = c(.85, .2),
            legend.justification = c("right", "top"),
            legend.box.background =  element_rect(color="white"),
        ),
    plotlist_alpha_effectsize[["Shannon"]] +
        labs(title = "") ,
    plotlist_alpha_effectsize[["Simpson"]] +
        labs(title = "") ,
    plt_summary_taxbars +
        geom_vline(xintercept = 5.5, linetype = "dashed", linewidth=1.5)+ 
        labs(title = "") ,
    plt_top_taxa_longit +
        labs(title = ""),
    plt_top_prevalence +
        labs(title = "") +
        theme_minimal() +
        theme(
            legend.position.inside = c(0.9, 0.25),
            axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1) 
        )+
        guides(fill = guide_colorbar(barwidth = 1, barheight = 12))
        )

p.final <- arrangeGrob(grobs=lapply(g,"+",margin), layout_matrix = lay)

(p <- as_ggplot(p.final) + # transform to a ggplot
  cowplot::draw_plot_label(label = c("a. Shannon Diversity", 
                                     "b. Simpson Diversity", 
                                     "c. Covariates: Shannon", 
                                     "d. Covariates: Simpson",
                                     "e. Longitudinal Trends of Prevalent Taxa", 
                                     "f. Prevalence and Abundance of Top Taxa", 
                                     "g. Median Composition - Genus"), 
                           size = 18, 
                           hjust = 0, 
                           vjust = 0,
                           x = c(0.01, 0.25, 0.55, 0.80, 0.01, 0.48, 0.01), 
                           y = c(0.98, 0.98, 0.98, 0.98, 0.65, 0.65, 0.32)))

ggsave(filename = file.path(fig_dir, "Fig2_Final.png"), p, width = 16, height = 20, bg = "white")


#-------------------------------------------------
# TLSS CLUSTER STABILITY
#-------------------------------------------------

# Identify samples where patients are consistent and don't vary between clusters
id_stable_flare <- data.frame(sample_data(ps_ad)) %>% 
  filter(study_period == "flare" & skin_type == "LE") %>% 
   group_by(study_id, kmeans_clust) %>% 
   summarize(sample_count = n(), .groups = "drop") %>% 
   filter(sample_count > 4) %>% 
   pull(study_id)

id_unstable_flare <- data.frame(sample_data(ps_ad)) %>% 
  filter(study_period == "flare" & skin_type == "LE") %>% 
  filter(!study_id %in% id_stable_flare) %>% 
  pull(study_id) %>% unique()


df_tlss_group <- data.frame(sample_data(ps_ad)) %>% 
  filter(study_period == "flare" & skin_type == "LE") %>% 
  select(study_id, skin_type, visit, total_tlss, kmeans_clust) %>% 
  mutate(
    stability = case_when(
      study_id %in% id_stable_flare ~ "stable",
      study_id %in% id_unstable_flare ~ "unstable"
      ),
    visit = as.numeric(visit),
    kmeans_clust = factor(kmeans_clust))

# Make a list containing the data sets
df_tlss_groups <- list(
  "stable" = df_tlss_group %>% filter(stability == "stable"),
  "unstable" = df_tlss_group %>% filter(stability == "unstable")
)

# Model the effect of visit on TLSS by cluster 

models_tlss_clust <- lapply(df_tlss_groups, function(x){
  lmerTest::lmer(total_tlss ~ as.numeric(visit) * kmeans_clust + (1|study_id), data = x)
})


#Can I plot this?

plt_tlss_clust_model <- lapply(c("stable", "unstable"), function(x){
  # Get the data to model
  df <- df_tlss_groups[[x]]

  # Create a new data set to make predictions on 
  df_pred_data <- 
  expand.grid(
    "visit" = unique(df$visit),
    "kmeans_clust" = unique(df$kmeans_clust)
  ) %>% 
  mutate(visit = as.numeric(visit)) 
 
  # Make predictions with the model
  predictions <- predict(models_tlss_clust[[x]], df_pred_data, re.form = NA, se.fit = TRUE)

  # Add confidence
  df_pred_data <- df_pred_data %>% 
  mutate(
    total_tlss = predictions$fit,
    se = predictions$se.fit,
    lower_ci = total_tlss - 1.96 * se,  # 95% CI lower bound
    upper_ci = total_tlss + 1.96 * se  # 95% CI upper bound
  )

  # Plot the results with confidence intervals
  plt_tlss_clust <-
  ggplot(df_pred_data, aes(x = visit, y = total_tlss, color = kmeans_clust, group = kmeans_clust)) +
    geom_line(
      data = df,
      stat="smooth",method = "lm",
      aes(x = as.numeric(visit),
          y = total_tlss, group = study_id, color = kmeans_clust), 
      alpha = 0.3)+
    #geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci, group = kmeans_clust),
    geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci, fill = kmeans_clust), alpha = 0.3) + # CI ribbon
    geom_line(linewidth= 1, alpha = 1)+
    #position = position_dodge(width = 0.3)) + 
    labs(
      title = "",
      x = "Visit",
      y = "TLSS Score",
      color = "Cluster",
      fill = "Cluster"
    )+
    ylim(0,12)
  
  # Make a plot, but faceted
  plt_tlss_clust_indiv <- plt_tlss_clust + facet_wrap(~kmeans_clust, ncol = 1)

  #Export as cowplot
  plt_tlss_clust_cowplot <- 
    cowplot::plot_grid(
      plt_tlss_clust + theme(legend.position = "none"), plt_tlss_clust_indiv,
      ncol = 2)
  
  return(plt_tlss_clust_cowplot)
})

names(plt_tlss_clust_model) <- c("stable", "unstable")


# Export the plots 
for(name in names(plt_tlss_clust_model)){
  png(file.path(fig_dir, paste0("plt_tlss_clust_model_", name, ".png")), 
      width = 8, 
      height = 8, 
      units = "in", 
      res = 300)
  print(plt_tlss_clust_model[[name]])
  dev.off()
}

#===========================
# Code for Plotting Figure3 
#===========================

########GIVES ERROR WITH study_id == x NEED TO FIX!!!!!!!!!!!!! UNtil then, I'm using an old version of the figure from scratch\

#Make plots for every patient #############################################

study_idx <- data.frame(sample_data(micro)) %>% 
  filter(skin_type %in% c("LE", "NL")) %>%
  pull(study_id) %>% 
  unique()

top_genus_studyid <- fantaxtic::top_taxa(micro_genus,
                                 n_taxa = 20,
                                 grouping = c("study_id", "skin_type", "visit"),
                                 FUN = median)

plotlist_patient_composition<-
lapply(study_idx, function(x){
  plt_summary_taxbars <- ggnested::ggnested(top_genus_studyid$top_taxa %>% filter(skin_type %in% c("LE", "NL"), study_id == x), 
                        aes(main_group = Family, 
                            sub_group = Genus,
                            x = visit, 
                            y = abundance),
                            main_palette = palette_micro) +
  geom_col(position = position_fill())+
  facet_wrap(~skin_type, ncol = 2) 
  })

names(plotlist_patient_composition) <- study_idx


# PCoAs 

a <- cowplot::plot_grid(
    plotlist = list_plt_pcoa[!names(list_plt_pcoa) %in% c("kmeans_clust", "optimal_clust", "ASV4", "ASV5", "ASV11")], 
    ncol = 5
)

b <- cowplot::plot_grid(
    plotlist = list_plt_pcoa[c("kmeans_clust")], 
    #plotlist = list_plt_pcoa[c("kmeans_clust", "optimal_clust")], 
    nrow = 1
)

c <- pltlist_flows[[1]]

d <- cowplot::plot_grid(
    plotlist = lapply(plotlist_patient_composition[c("27", "22", "18", 
                                                     "05", "28", "25",
                                                     "04", "10", "29")], function(x){
        x + theme(legend.position = "none")
    }),
    labels = c("Cluster 1: Staphylococcus (ASV2) Dominated", 
               "Cluster 2: Cutibacterium (ASV1) Dominated",
               "Cluster 3: Diverse Microbiome"),
    hjust = 0, 
    vjust = 0.8,
    label_x = c(0.1, 0.1, 0.1),
    ncol = 3) 

e <- plt_tlss_clust_model[["stable"]]


# Make Main plot 


lay <- rbind(c(1,1,1,1), 
             c(2,2,3,3), 
             c(4,4,4,4))

row_heights = c(0.75,1,1)

margin <- theme(plot.margin = unit(c(0.5,0.5,0.5,0.5,0.5,0.5), "cm"))

g <- list(a,b,c,d) #PLOTS GO HERE 

p.final <- arrangeGrob(grobs=lapply(g,"+",margin), 
    heights = unit(row_heights, "null"), 
    layout_matrix = lay)

(p <- as_ggplot(p.final) + # transform to a ggplot
  cowplot::draw_plot_label(label = c("A. PCoA Analysis", 
                                     "B. K-means Clustering of Microbiome Composition", 
                                     "C. Longitudinal Cluster Stability", 
                                     "D. Representative Samples "), #LABELS GO HERE
                           size = 18, 
                           hjust = 0, 
                           vjust = 0,
                           x = c(0.01, 0.01, 0.48, 0.01), 
                           y = c(0.98, 0.72, 0.72, 0.365)))

ggsave(filename =  file.path(fig_dir, "Fig3_Final.png"), p, width = 16, height = 20, bg = "white")

#---------------
# TLSS Cluster Stability 
#---------------

# Identify samples where patients are consistent and don't vary between clusters
id_stable_flare <- data.frame(sample_data(ps_ad)) %>% 
  filter(study_period == "flare" & skin_type == "LE") %>% 
   group_by(study_id, kmeans_clust) %>% 
   summarize(sample_count = n(), .groups = "drop") %>% 
   filter(sample_count > 4) %>% 
   pull(study_id)

id_unstable_flare <- data.frame(sample_data(ps_ad)) %>% 
  filter(study_period == "flare" & skin_type == "LE") %>% 
  filter(!study_id %in% id_stable_flare) %>% 
  pull(study_id) %>% unique()


df_tlss_group <- data.frame(sample_data(ps_ad)) %>% 
  filter(study_period == "flare" & skin_type == "LE") %>% 
  select(study_id, skin_type, visit, total_tlss, kmeans_clust) %>% 
  mutate(
    stability = case_when(
      study_id %in% id_stable_flare ~ "stable",
      study_id %in% id_unstable_flare ~ "unstable"
      ),
    visit = as.numeric(visit),
    kmeans_clust = factor(kmeans_clust))

# Make a list containing the data sets
df_tlss_groups <- list(
  "stable" = df_tlss_group %>% filter(stability == "stable"),
  "unstable" = df_tlss_group %>% filter(stability == "unstable")
)


# Model the effect of visit on TLSS by cluster 

models_tlss_clust <- lapply(df_tlss_groups, function(x){
  lmerTest::lmer(total_tlss ~ as.numeric(visit) * kmeans_clust + (1|study_id), data = x)
})


#Can I plot this?

plt_tlss_clust_model <- lapply(c("stable", "unstable"), function(x){
  # Get the data to model
  df <- df_tlss_groups[[x]]

  # Create a new data set to make predictions on 
  df_pred_data <- 
  expand.grid(
    "visit" = unique(df$visit),
    "kmeans_clust" = unique(df$kmeans_clust)
  ) %>% 
  mutate(visit = as.numeric(visit)) 
 
  # Make predictions with the model
  predictions <- predict(models_tlss_clust[[x]], df_pred_data, re.form = NA, se.fit = TRUE)

  # Add confidence
  df_pred_data <- df_pred_data %>% 
  mutate(
    total_tlss = predictions$fit,
    se = predictions$se.fit,
    lower_ci = total_tlss - 1.96 * se,  # 95% CI lower bound
    upper_ci = total_tlss + 1.96 * se  # 95% CI upper bound
  )

  # Plot the results with confidence intervals
  plt_tlss_clust <-
  ggplot(df_pred_data, aes(x = visit, y = total_tlss, color = kmeans_clust, group = kmeans_clust)) +
    geom_line(
      data = df,
      stat="smooth",method = "lm",
      aes(x = as.numeric(visit),
          y = total_tlss, group = study_id, color = kmeans_clust), 
      alpha = 0.3)+
    #geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci, group = kmeans_clust),
    geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci, fill = kmeans_clust), alpha = 0.3) + # CI ribbon
    geom_line(linewidth= 1, alpha = 1)+
    #position = position_dodge(width = 0.3)) + 
    labs(
      title = "",
      x = "Visit",
      y = "TLSS Score",
      color = "Cluster",
      fill = "Cluster"
    )+
    ylim(0,12)
  
  # Make a plot, but faceted
  plt_tlss_clust_indiv <- plt_tlss_clust + facet_wrap(~kmeans_clust, ncol = 1)

  #Export as cowplot
  plt_tlss_clust_cowplot <- 
    cowplot::plot_grid(
      plt_tlss_clust + theme(legend.position = "none"), plt_tlss_clust_indiv,
      ncol = 2)
  
  return(plt_tlss_clust_cowplot)
})

names(plt_tlss_clust_model) <- c("stable", "unstable")


# Export the plots 
for(name in names(plt_tlss_clust_model)){
  png(file.path(fig_dir, paste0("plt_tlss_clust_model_", name, ".png")), 
      width = 8, 
      height = 8, 
      units = "in", 
      res = 300)
  print(plt_tlss_clust_model[[name]])
  dev.off()
}


#------------------
# Species Clusters
#------------------

# Staph OTUs

ps_species <- tax_glom(micro, "Species")
ps_species_rel <- transform_sample_counts(ps_species, function(x) x / sum(x))
ps_staph <- subset_taxa(ps_species_rel, Species %in% c("aureus", "epidermidis", "acnes"))


# Get the LE and Treat samples 
ps_species_rel <- subset_samples(ps_species_rel, skin_type == "LE" & study_period == "flare")

df <- data.frame(otu_table(ps_species_rel)) %>%
  rownames_to_column("sample") %>%
  pivot_longer(!sample, names_to = "taxa", values_to = "counts") %>%
  left_join(df_kmeans, by = "sample") %>%
  left_join(
    data.frame(sample_data(ps_species)) %>% 
      rownames_to_column("sample"), 
    by = "sample"
  ) %>%  
  group_by(kmeans_clust, study_id, taxa) %>% 
  summarize(mean = mean(counts), sd = sd(counts)) %>%
  group_by(kmeans_clust, taxa) %>% 
  summarize(mean = mean(mean), .groups = "drop") %>%
  left_join(df_asv_names, by = "taxa") %>% 
  group_by(kmeans_clust) %>% 
  slice_max(mean, n = 10) %>% 
  ungroup()

plt_species_clust<- 
  ggnested::ggnested(df,
           aes(x = kmeans_clust, 
                      y = mean, 
                      main_group = Genus, 
                      sub_group = bac_name))+
    geom_col()+
    theme(legend.position = "right", 
          legend.text = element_markdown(size = 8),
          legend.key.size = unit(0.5, "cm"))+
    labs(title = "Relative abudance of Species-Level Taxa during Flare",
         x = "K-means Cluster",
         y = "Mean Relative Abundance per Participant (Flare Period)",
         caption = "*Displayed taxa are the top-10 most abundant per cluster")+
    guides(fill = guide_legend(ncol = 1))


png(file.path(fig_dir, "plt_clust_species.png"), width = 7, height = 6, units = "in", res = 300)
plt_species_clust
dev.off()

#-----------------------------------------------------------------------
# Staphylococcus elicits immune response in early/low severity flares 
#-----------------------------------------------------------------------

df_rna <- read_delim(file.path(tab_dir, "01_rna_preprocessed.csv")) %>% 
  column_to_rownames("gene")

gene_info <- read_delim(file_paths[["gene_list"]])

# Make the metadata 
df_rna_meta <- meta %>% 
  filter(sample %in% colnames(df_rna)) %>% 
  #Left join the microbiome data
  left_join(
    data.frame(sample_data(ps_ad)) %>% 
      rownames_to_column("sample_micro") %>% 
      select(study_id, visit, skin_type, kmeans_clust, starts_with("ASV")),
    by = c("study_id", "visit", "skin_type")) %>% 
  select(sample, study_id, visit, study_period, total_tlss, kmeans_clust, starts_with("ASV")) %>% 
  column_to_rownames("sample") %>%
  filter(study_period == "flare") %>%
  mutate(level_asv2 = ifelse(ASV2 > 0.3, "high_asv2", "low_asv2")) %>% 
  mutate(high_tlss = ifelse(total_tlss > 5, "high_tlss", "low_tlss")) %>%
  filter(!is.na(level_asv2) & !is.na(total_tlss)) %>%
  mutate(total_tlss == scale(total_tlss))

list_res_asv2_deseq<-
lapply(c("high_tlss", "low_tlss"), function(x){
  
  df_meta_filt <- df_rna_meta %>% filter(high_tlss == x)

  dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = df_rna[,rownames(df_meta_filt)],
  colData = df_meta_filt,
  design = ~ level_asv2)

  dds <- DESeq(dds)

  #Get Results
  res <- results(dds, contrast= c("level_asv2", "high_asv2", "low_asv2"))

  #Extract significant results
  res_sig <- data.frame(res) %>% 
  filter(padj < 0.05 & abs(log2FoldChange) > 1) %>% 
  arrange(padj) %>% 
  rownames_to_column("gene") %>% 
  left_join(gene_info, by = c("gene" = "ensembl_gene_id"))

  return(list(
    "dds" = dds, 
    "res" = res,
    "res_sig" = res_sig
  ))
})

names(list_res_asv2_deseq) <- c("high_tlss", "low_tlss")

df_sig_genes_ASV2 <- 
  list(
    "high_tlss" = list_res_asv2_deseq$high_tlss$res_sig, 
    "low_tlss" = list_res_asv2_deseq$low_tlss$res_sig
    ) %>% bind_rows(.id = "tlss")

write_csv(df_sig_genes_ASV2, file.path(tab_dir, "df_deseq_asv2_tlss.csv"))

#----------------------------
# Plot Staph TLSS Groups 
#----------------------------

# Make a plot to summarize 
plt_staph_tlss_deseq <- df_rna_meta %>% 
  ungroup() %>% 
  ggplot(aes(x = level_asv2, 
             y = total_tlss,
             color = visit,
             shape = kmeans_clust)) +
  #geom_boxplot(width = 0.5)+
  geom_jitter(width = 0.1) +
  scale_color_viridis_d() +
  facet_wrap(~high_tlss)

ggsave(file.path(fig_dir, "plt_staph_highlowTLSS.png"), 
       plt_staph_tlss_deseq, height = 5, width = 5)


#########################
#Code to make Figure 4 
#########################

a <- plt_tlss_clust_model[["stable"]]
b <- plt_species_clust
c <- plt_staph_tlss_deseq

d <- EnhancedVolcano::EnhancedVolcano(
        list_res_asv2_deseq[["low_tlss"]]$res, 
        x='log2FoldChange',
        y='pvalue',
        lab=rownames((list_res_asv2_deseq[["high_tlss"]]$res))) +
         theme(legend.position = "bottom")+
         guides(fill = guide_legend(ncol = 2))

# Make the plot 

lay <- rbind(c(1,2), c(3,4))

#row_heights = c(0.75,1,1)

margin <- theme(plot.margin = unit(c(0.5,0.5,0.5,0.5,0.5,0.5), "cm"))

g <- list( #PLOTS GO HERE and adding some small mods 
  a + 
    labs(title = "BLAH"),
  b + 
    labs(title = ""),
  c,
  d + 
    labs(title = "", subtitle = "") 
  ) 

p.final <- arrangeGrob(grobs=lapply(g,"+",margin), 
    #heights = unit(row_heights, "null"), 
    layout_matrix = lay)

(p <- as_ggplot(p.final) + # transform to a ggplot
  cowplot::draw_plot_label(label = c("A. Longitudinal TLSS Progression by \n Microbiome Cluster", 
                                     "B. Species-Level OTU Composition", 
                                     "C. Total TLSS score vs ASV2(Staph) Level",
                                     "D. Differentially Expressed Host Genes:\n High vs. Low ASV2 (TLSS<5)"), #LABELS GO HERE
                           size = 17, 
                           hjust = 0, 
                           vjust = 0,
                           x = c(0.01, 0.5, 0.01, 0.5), 
                           y = c(0.965, 0.98, 0.5,0.47)))

ggsave(file.path(fig_dir, "Fig4_Final.png"), p, width = 13, height = 16, bg = "white")


#-------------------------------------
# Cytokine Analysis
#--------------------------------------

library(purrr)
library(broom)

df_cyto <- read_delim(file.path(tab_dir, "01_cyto.csv"))

df_cyto <- df_cyto %>% 
  pivot_longer(!sample, names_to = "cytokine", values_to = "conc") %>% 
  left_join(meta, by = "sample") %>%
  filter(!is.na(visit)) %>% 
  mutate(skin_type = factor(skin_type),
         log2_conc = log2(conc)
  )

# Add kmeans clust data

df_cyto <- df_cyto %>% 
  left_join(
    data.frame(sample_data(ps_ad)) %>% 
      select(study_id, visit, skin_type, kmeans_clust),
      by = c("study_id", "visit", "skin_type")
    )

# For each cytokine, do pairwise test to test for difference 
df_cyto_diff<-
  df_cyto %>%
    filter(!skin_type == "SK") %>% 
    group_by(cytokine, study_period, study_id, visit) %>%
    summarize(diff = diff(log2_conc), .groups = 'drop')

# Perform t-test grouped by cytokine
df_cyto_diff_ttest <- df_cyto_diff %>%
  filter(!study_period == "control") %>%
  group_by(cytokine) %>%
  nest() %>%                                 # Nest data by cytokine
  mutate(
    t_test = map(data, ~ t.test(diff ~ study_period, data = .x)), # Perform t-test
    tidy_results = map(t_test, tidy)                              # Tidy the results
  ) %>%
  select(cytokine, tidy_results) %>%        # Select relevant columns
  unnest(tidy_results) %>% 
  mutate(padj = p.adjust(p.value)) %>% 
  arrange(padj)

# Model 

df_cyto_lmer <- df_cyto %>% 
  filter(!study_period == "control", skin_type %in% c("LE", "NL")) %>%
  group_by(cytokine, study_period) %>%
  nest() %>% 
  mutate(
    lmer_mod = map(data, ~ lmerTest::lmer(log2_conc ~ visit_rel * skin_type + kmeans_clust + (1|study_id), data = .x)),
    lmer_res = map(lmer_mod, broom.mixed::tidy)
  ) %>%
  select(cytokine, lmer_res) %>% 
  unnest(cols = lmer_res) %>% 
  mutate(padj = p.adjust(p.value))

#Get Significant Fixed Effects
df_cyto_lmer_sig <- df_cyto_lmer  %>%
  filter(effect == "fixed", padj < 0.05, !term=="(Intercept)")

write_csv(df_cyto_lmer_sig, file.path(tab_dir, "df_cyto_lmer.csv"))

# Plot lmer fixed effects 

# Filter for fixed effects during flare periods
fixed_effects_flare <- df_cyto_lmer  %>%
  filter(effect == "fixed", study_period == "flare", !term=="(Intercept)")

plt_cytokine_effects<-
ggplot(fixed_effects_flare, aes(x = term, y = estimate, color = cytokine)) +
  geom_point(position = position_dodge(width = 0.5), size = 3) + # Points for estimates
  geom_errorbar(aes(ymin = estimate - std.error, ymax = estimate + std.error), 
                position = position_dodge(width = 0.5), width = 0.2) + # Error bars
  facet_wrap(~cytokine, scales = "free") + # One panel per cytokine
  theme_minimal() +
  labs(
    title = "Effect Sizes of Fixed Effects for Cytokines During Flare Periods",
    x = "Fixed Effect Term",
    y = "Estimate (with Standard Error)",
    color = "Cytokine"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Cytokine overall concentration plots 

cytokines <- unique(df_cyto$cytokine)

plt_cytokine_list <- lapply(cytokines, function(x){
  df <- df_cyto %>% 
    filter(study_period == "flare" & cytokine == x) %>% 
    mutate(skin_type = droplevels(factor(skin_type)))

  # Mannually add jittering
  df_jittered <- df %>%
   mutate(jittered_x = as.numeric(skin_type) + runif(n(), min = -0.1, max = 0.1)) # Apply jitter manually

  #Make the plot 
  ggplot() +
   geom_point(data = df_jittered, aes(x = jittered_x, y = log2_conc, color = skin_type), 
               size = 2, alpha = 0.7) + # Jittered points
   geom_line(data = df_jittered, aes(x = jittered_x, y = log2_conc, group = interaction(study_id, visit)), 
             color = "gray", alpha = 0.5) + # Connecting lines
   geom_boxplot(data = df, aes(x = skin_type, y = log2_conc, color = skin_type),
                width = 0.2, outlier.shape = NA, alpha = 0.5) + # Boxplot
   labs(
     title = x,
     x = "Skin Type",
     y = "Log2(Concentration)",
     color = "Skin Type"
   ) +
   scale_x_discrete(labels = levels(df$skin_type)) + # Ensure x-axis has correct labels
   theme_minimal() + # Minimal theme
   theme(
     legend.position = "bottom",
     text = element_text(size = 12)
   )
})

#Cytokine linear trends 
plt_cytokine_list_longit <- lapply(cytokines, function(x){
  df <- df_cyto %>% 
    filter(study_period == "flare" & cytokine == x) %>% 
    mutate(skin_type = droplevels(factor(skin_type)))

  # Mannually add jittering
  df_jittered <- df %>%
   mutate(jittered_x = as.numeric(visit) + runif(n(), min = -0.1, max = 0.1)) # Apply jitter manually

  #Make the plot 
  ggplot() +
   geom_point(data = df_jittered, aes(x = jittered_x, y = log2_conc, color = skin_type), 
               size = 2, alpha = 0.7) + # Jittered points
   geom_line(data = df_jittered, aes(x = jittered_x, y = log2_conc, group = interaction(study_id,skin_type)), 
             color = "gray", alpha = 0.5) + # Connecting lines
   geom_boxplot(data = df, aes(x = visit, y = log2_conc, color = skin_type),
                width = 0.2, outlier.shape = NA, alpha = 0.5) + # Boxplot
   geom_smooth(data = df, aes(x = as.numeric(visit), y = log2_conc, color = skin_type),
             method = "loess", se = F, linewidth = 1, alpha = 0.5) + 
   labs(
     title = x,
     x = "Skin Type",
     y = "Log2(Concentration)",
     color = "Skin Type"
   ) +
   scale_x_discrete(labels = levels(df$visit)) + # Ensure x-axis has correct labels
   theme_minimal() + # Minimal theme
   theme(
     legend.position = "none",
     text = element_text(size = 12)
   )
})

names(plt_cytokine_list_longit) <- cytokines

plt_cytokine_skin <- cowplot::plot_grid(plotlist = plt_cytokine_list, ncol = 4)
plt_cytokine_skin_longit <- cowplot::plot_grid(plotlist = plt_cytokine_list_longit, ncol = 2)

ggsave(file.path(fig_dir, "plt_cytokine_skin.png"), plt_cytokine_skin, width = 16, height = 13)
ggsave(file.path(fig_dir, "plt_cytokine_skin_longit.png"), plt_cytokine_skin_longit, width = 16, height = 20)


#----------------------------
# MIXCR Analysis 
#----------------------------
mixcr_clone <- read_delim(file_paths[["mixcr_data"]])
mixcr_qc <- read_delim(file_paths[["mixcr_qc"]])

rna_key <- read_delim(file_paths[["rna_key"]])
df_kmeans <- read_delim(file.path(tab_dir, "df_micro_kmeans.csv"))

#Import and filter mixcr data -----------------------------------------
mixcr_clone <- mixcr_clone %>% 
  mutate(sample = standardizeNames(.$sample, type = "rna", rna_key = rna_key)) %>% 
  left_join(meta, by = "sample")

mixcr_qc <- mixcr_qc %>% 
  mutate(sample = standardizeNames(.$sample, type = "rna", rna_key = rna_key)) %>% 
  left_join(meta, by = "sample") %>%
  left_join(df_kmeans %>% 
              mutate(sample = gsub("16S", "RNA", sample)),
            by = "sample") 


# Only use samples that were used for the rna analysis 
mixcr_clone <- mixcr_clone %>% filter(sample %in% meta$sample)
mixcr_qc <- mixcr_qc %>% filter(sample %in% meta$sample)


# Process Mixcr_QC data -----------------------------------------------

df <- mixcr_qc %>% 
  mutate(
    visit_rel = as.numeric(visit_rel) - 1,
    prcnt_aligned_logit = log(prcnt_aligned / (100 - prcnt_aligned)),
    CPM = (n_aligned / n_processed) * 10e6,
    CPM_adj = (CPM + 0.1) / (max(CPM) + 0.1 + 1e-10),
    logit_CPM = log(CPM_adj / (1 - CPM_adj))
  )


# Mixed Effects Models of immune chain CPM  -------------------------------------------

#Flare 
model1 <- lmerTest::lmer(log2(CPM) ~ visit_rel * skin_type + (1|study_id), data = df %>% filter(study_period == "flare" & !skin_type == "SK"))
summary(model1)

#Treatment 
model2 <- lmerTest::lmer(log2(CPM) ~ visit_rel * skin_type + (1|study_id), data = df %>% filter(study_period == "treatment" & !skin_type == "SK"))
summary(model2)

#Test kmeans clust - not including for now. 
#model3 <- lmerTest::lmer(log2(CPM) ~ visit_rel * skin_type *kmeans_clust + (1|study_id), data = df %>% filter(study_period == "flare" & !skin_type == "SK"))
#model4 <- lmerTest::lmer(log2(CPM) ~ visit_rel * skin_type *kmeans_clust + (1|study_id), data = df %>% filter(study_period == "treatment" & !skin_type == "SK"))

# Analyze Chain Composition -----------------------------------------------------------------------

chains <- c("IGH","IGK","IGL","TRA","TRAD","TRB","TRG","TRD")

df_chain_comp <- mixcr_qc %>% 
  mutate(across(all_of(paste0("n_", chains)), ~ . / n_aligned)) %>% 
  select(sample, study_id, visit, study_period, skin_type, contains(chains), kmeans_clust) %>% 
  pivot_longer(starts_with("n_"), names_to = "chain", values_to = "abundance")

# Immunarch Analysis -----------------------------------------------------------------------------

library(immunarch)

# Get file paths for TRA clone data, cache for later 

tra_samples <- unique(mixcr_clone %>% filter(CloneType == "TRA") %>% pull(unique(sample)) %>% names(.))

tra_files <- file.path(file_paths[["mixcr_base"]], tra_samples, paste0(tra_samples, ".clones_TRA.tsv"))

# Read in to Immunarch and cache for later 
tra_immunarch <- repLoad(tra_files)
#write_rds(tra_immunarch, "scratch/tra_immunarch.rds")

#tra_immunarch <- read_rds(file.path(base_dir, "/scratch/tra_immunarch.rds"))

#Add in the metadata 
tra_immunarch$meta <- tra_immunarch$meta %>% 
  mutate(sample = gsub("\\.clones_TRA", "", Sample), 
         sample = standardizeNames(sample, type = "rna", rna_key = rna_key)
  ) %>% left_join(meta, by = "sample")

# Do the number of clone types change over time?--------------------------------------------------------------

n_clones_by_chain <- mixcr_clone %>% 
    filter(sample %in% df$sample) %>%
    group_by(sample, CloneType) %>% 
    summarize(n_clones = n(), .groups = "drop") %>% 
    left_join(meta, by = "sample") %>%
    split(., .$CloneType)

test_flare <- 
lapply(n_clones_by_chain, function(x){
   df <- x %>% filter((!skin_type == "SK") & study_period == "flare")

  lm_clones <- lmerTest::lmer(log2(n_clones) ~ as.numeric(visit_rel) * skin_type + (1|study_id), data = df)
  summary(lm_clones)
})

test_treat <- 
lapply(n_clones_by_chain, function(x){
   df <- x %>% filter((!skin_type == "SK") & study_period == "treatment")

  lm_clones <- lmerTest::lmer(log2(n_clones) ~ as.numeric(visit_rel) * skin_type + (1|study_id), data = df)
  summary(lm_clones)
})

plt_n_clones_chain <- 
n_clones_by_chain %>% 
  bind_rows() %>% 
  group_by(study_period, CloneType, skin_type) %>% 
  filter(CloneType %in% c("TRA", "TRB")) %>% 
  #summarize(mean_n_clones = mean(n_clones)) %>% 
  ggplot(aes(x=CloneType, y = n_clones, color = skin_type))+
    geom_boxplot()+
    facet_wrap(~study_period)


plt_n_clones_chain_all <- 
n_clones_by_chain %>% 
  bind_rows() %>% 
  group_by(study_period, CloneType, skin_type) %>% 
  #filter(CloneType %in% c("TRA", "TRB")) %>% 
  #summarize(mean_n_clones = mean(n_clones)) %>% 
  ggplot(aes(x=CloneType, y = n_clones, color = skin_type))+
    geom_boxplot()#+
    #facet_wrap(~study_period)

plt_n_clones_longit <- n_clones_by_chain %>% 
  bind_rows() %>% 
  group_by(study_period, CloneType, skin_type) %>% 
  filter(CloneType %in% c("TRA", "TRB")) %>% 
  #summarize(mean_n_clones = mean(n_clones)) %>% 
  ggplot(aes(x=visit, y = n_clones, color = skin_type))+
    geom_line(aes(group=interaction(study_id, skin_type)), alpha = 0.3)+
    geom_boxplot()+
    facet_wrap(~CloneType)

ggsave(file.path(base_dir, "/scratch/plt_n_clones_chain.png"), plt_n_clones_chain, width = 8, height = 8, units = "in")
ggsave(file.path(base_dir, "/scratch/plt_n_clones_longit.png"), plt_n_clones_longit, width = 8, height = 8, units = "in")

# Check that it's not just because of the counts 

mixcr_qc %>% 
    ggplot(aes(x=visit, y = n_aligned, color = skin_type))+
    geom_line(aes(group=interaction(study_id, skin_type)), alpha = 0.3)+
    geom_boxplot()+
    ylim(c(0,5000)) +
    facet_wrap(~study_period, scales = "free_x")


# Do the diversity change over time?--------------------------------------------------------------

repFilter(tra_immunarch, .method = "by.meta", .query = list(skin_type = include("LE")))$meta
test <- repFilter(tra_immunarch, .method = "by.repertoire", .query = list(n_clonotypes = morethan(3)))

div_chao <- repDiversity(test$data, "chao1")
p2 <- vis(div_chao, .by = c("skin_type", "visit"), .meta = test$meta)

#Yes, seems like for LE skin,but not NL 

#=======
#Plots
#========

#Total 
plt_log2CPM_skin_type <- 
ggplot(df, aes(x = skin_type, y = log2(CPM), color = study_period))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitterdodge(jitter.width = 0.1))

ggsave(file.path(base_dir, "/scratch/plt_log2CPM_skin_type.png"), plt_log2CPM_skin_type, width = 8, height = 8, units = "in")

# Longitudinal CPM over time 
plt_log2CPM_longit <- 
ggplot(df %>% filter(!skin_type == "SK"), aes(x = visit, y = log2(CPM), color = skin_type, group = interaction(skin_type, study_id))) +
  geom_line(alpha = 0.3)+
  geom_smooth(aes(group = skin_type))


# Global Chain Types 
plt_global_chains <- df_chain_comp %>% 
  ggplot(aes(x=chain, y= abundance, color = skin_type)) + 
    geom_point(position = position_jitterdodge(jitter.width = 0.1), 
               alpha = 0.5) + 
    geom_boxplot(outlier.shape = NA)

ggsave(file.path(base_dir, "/scratch/plt_global_chains.png"), plt_global_chains, width = 8, height = 8, units = "in")

#Visualize Chain Composition 

chains_cols <- c(
  "n_IGH" = "#1f78b4",
  "n_IGK" = "#a6cee3",
  "n_IGL" = "#b2df8a",
  "n_TRA" = "#e31a1c",
  "n_TRAD" = "#453c49",
  "n_TRB" = "#ff7f00",
  "n_TRG" = "#6a3d9a",
  "n_TRD" = "#cab2d6"
)

plt_chaincomp <- 
  ggplot(df_chain_comp %>% filter(!study_period == "control"),
    aes(x = visit, y = abundance, fill = chain))+
    geom_bar(position = "stack", stat = "identity")+
    facet_wrap(~study_id + skin_type, ncol = 2)+
    scale_fill_manual(values = chains_cols)+
    coord_flip()+
    theme(
      plot.title = element_blank(),
      strip.background = element_blank(),
      strip.text.x = element_blank(),
      legend.position = "bottom"
    )



ggsave(file.path(base_dir, "/scratch/plt_chaincomp.png"), plt_chaincomp, width = 8, height = 20, units = "in", bg = "white")
  

#---------------------------
# Lipid Analysis 
#---------------------------

lipid <- read_delim(file.path(tab_dir, "01_lipid_preprocessed.csv"))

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
    summarize(total_pmol = sum(concentration)) %>% 
    left_join(meta, by = "sample") 

write_delim(df_lipid_total, file.path(tab_dir, "df_lipid_total.csv"))

# Lipid Groups 
df_lipid_groups <-   
  lipid_long %>% 
  group_by(sample, lipid_group) %>% 
  summarize(group_pmol = sum(concentration)) %>% 
  mutate(total_pmol = sum(group_pmol),
         abund_prcnt = (group_pmol / total_pmol) * 100) %>% 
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

write_delim(top_lipid_stats, file.path(tab_dir, "df_top_lipid_stats.csv"))

# Does total pmol of lipids change over time? -------------------------------------------------

# Define models and corresponding filters
models <- tibble(
  model_name = c("Flare", "Treatment", "Treatment_LE", "Treatment_NL"),
  formula = list(
    log2(total_pmol) ~ visit_rel * skin_type + (1|study_id),
    log2(total_pmol) ~ visit_rel * skin_type + (1|study_id),
    log2(total_pmol) ~ visit_rel + (1|study_id),
    log2(total_pmol) ~ visit_rel + (1|study_id)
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

write_delim(df_total_lipid_res, file.path(tab_dir, "df_total_lipid_models.csv"))
# Check the residuals 

# par(mfrow = c(2,2), mar = c(3, 3, 2, 1)) 
# lapply(models$model, function(x) {
#   qqnorm(residuals(x), main = deparse(substitute(x)))
#   qqline(residuals(x), col = "red")
# })

#Looks alright normal 

# Examining Lipid Compositions ------------------------------------------------------------------

minimum_pmol <- 0 #Models are skewed due to low concentration samples. They look more normal by filtering >30 pmol

# Initialize lists to store models and results separately
lipid_group_models <- list()
lipid_group_results <- list()

for (lipid_name in unique(df_lipid_groups$lipid_group)) {
  data_subset <- subset(df_lipid_groups, lipid_group == lipid_name & group_pmol > minimum_pmol)
  
  models <- tibble(
    model_name = c("Flare", "Treatment", "Treatment_LE", "Treatment_NL"),
    formula = list(
      log2(group_pmol) ~ visit_rel * skin_type + (1|study_id),
      log2(group_pmol) ~ visit_rel * skin_type + (1|study_id),
      log2(group_pmol) ~ visit_rel + (1|study_id),
      log2(group_pmol) ~ visit_rel + (1|study_id)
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
ggplot(df_lipid_groups, aes(x = fct_reorder(lipid_group, desc(abund_prcnt)), y = abund_prcnt))+
 geom_boxplot(outlier.shape = NA) +
 geom_jitter(width = 0.08, alpha = 0.05)

ggsave(file.path(base_dir, "/scratch/plt_lipid_groups.png"), plt_lipid_groups , width = 8, height = 8, units = "in", bg = "white")

# Total Lipid Over Time ---

plot_total_lipid_longit <- 
  ggplot(df_lipid_total %>% mutate(facet_group = ifelse(skin_type == "SK", "SK", "LE & NL")), 
         aes(x = as.character(visit), 
             y = log2(total_pmol), 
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
  
ggsave(file.path(base_dir, "/scratch/plt_lipid_longitudinal.png"), plot_total_lipid_longit, width = 10, height = 4, units = "in", bg = "white")


# Lipid Groups over time --- LE vs NL 

test <- 
df_lipid_groups %>% 
  filter(!skin_type == "SK") %>%
  ggplot(aes(x = as.factor(visit), y = log2(group_pmol), color = skin_type))+
    geom_point(position = position_jitterdodge(jitter.width = 0.05), alpha = 0.5, size = 2)+
    #geom_line(aes(group = interaction(study_id, skin_type), alpha = 0.1))+
    facet_grid(rows = vars(lipid_group), cols = vars(study_period), scales = "free")+
    geom_smooth(aes(group = skin_type))

ggsave(file.path(base_dir, "/scratch/test1.png"), test, width = 8, height = 16, units = "in", bg = "white")


# Lipid Groups over by group --- L2FC LE-NL per patient 
list_plt_lipid_groups <- lapply(unique(df_lipid_groups$lipid_group), function(lipid_name) {
 #Make the plot 
  plt_lipid <- 
  df_lipid_groups %>% 
    ungroup() %>% 
    filter(skin_type != "SK" & lipid_group == lipid_name) %>% 
    select(lipid_group, study_id, study_period, visit, skin_type, group_pmol) %>% 
    pivot_wider(names_from = skin_type, values_from = group_pmol) %>% 
    mutate(diff = log2(LE) - log2(NL)) %>% 
    ggplot(aes(x = as.factor(visit), y = diff)) + 
      geom_point(position = position_jitter(width = 0.05))+
      facet_grid(cols = vars(study_period), rows = vars(lipid_group), scales = "free")+
      geom_line(aes(group = study_id), alpha = 0.1)+
      geom_hline(yintercept = 0, linetype = "dashed")+
      geom_smooth(aes(group = 1), color = "red")
  #Export single plot file 
  plt_path <- file.path(fig_dir, paste0("plt_", lipid_name, "_diff_longit.png"))
  ggsave(plt_path, plt_lipid, width = 8, height = 4, units ="in")
  #Return plot for later 
  return(plt_lipid)
})
