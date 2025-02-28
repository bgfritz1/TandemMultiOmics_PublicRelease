## ---------------------------------------
##
## Script name: XX_MixcrAnalysis.R
##
## Purpose of script:
## This script performs the analysis of the
## Mixcr output, which examines the immune cell repertoire
##
##
## Author: Blaine Fritz
##
## Date Created: 2025-02-28
##
## Email: bgfritz@sund.ku.dk
##
## ---------------------------------------

# Setup ------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

#Import Data ---------------------------------------------------------------
mixcr_clone <- read_delim(file_paths[["mixcr_data"]])
mixcr_qc <- read_delim(file_paths[["mixcr_qc"]])
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))
rna_key <- read_delim(file_paths[["rna_key"]])

#Import and filter mixcr data -----------------------------------------------

mixcr_clone <- mixcr_clone %>% 
  mutate(sample = standardizeNames(.$sample, type = "rna", rna_key = rna_key)) %>% 
  left_join(meta, by = "sample")

mixcr_qc <- mixcr_qc %>% 
  mutate(sample = standardizeNames(.$sample, type = "rna", rna_key = rna_key)) %>% 
  left_join(meta, by = "sample") 

# Only use samples that were used for the rna analysis 
mixcr_clone <- mixcr_clone %>% filter(sample %in% meta$sample)
mixcr_qc <- mixcr_qc %>% filter(sample %in% meta$sample)


# Process Mixcr_QC data -----------------------------------------------

df <- mixcr_qc %>% 
  mutate(
    visit_rel = as.numeric(visit_rel) - 1,
    #prcnt_aligned_logit = log(prcnt_aligned / (100 - prcnt_aligned)),
    CPM = (n_aligned / n_processed) * 10e6,
    CPM_adj = (CPM + 0.1) / (max(CPM) + 0.1 + 1e-10),
    logit_CPM = log(CPM_adj / (1 - CPM_adj))
  )


# Mixed Effects Models of immune chain CPM  ------------------------------

#Flare 
model1 <- lmerTest::lmer(log2(CPM) ~ visit_rel * skin_type + (1|study_id),
                         data = df %>%
                           filter(study_period == "flare" &
                                    !skin_type == "SK"))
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
  select(sample, study_id, visit, study_period, skin_type, contains(chains)) %>% 
  pivot_longer(starts_with("n_"), names_to = "chain", values_to = "abundance")

# Immunarch Analysis -----------------------------------------------------------------------------

# Get file paths for TRA clone data, cache for later 

tra_samples <- unique(
  mixcr_clone %>% filter(CloneType == "TRA") %>% pull(unique(sample)) %>% names(.))

tra_files <- paste0(file_paths[["mixcr_base"]], "/", tra_samples, "/", tra_samples, ".clones_TRA.tsv")

# Read in to Immunarch and cache for later 
#tra_immunarch <- repLoad(tra_files)
#write_rds(tra_immunarch, paste0(rds_dir, "/tra_immunarch.rds"))
tra_immunarch <- read_rds(paste0(rds_dir, "/tra_immunarch.rds"))

# Add in the metadata 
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


ggsave(paste0(fig_dir, "/plt_n_clones_chain.png"), plt_n_clones_chain, width = 8, height = 8, units = "in")
ggsave(paste0(fig_dir, "/plt_n_clones_longit.png"), plt_n_clones_longit, width = 8, height = 8, units = "in")

# Check that it's not just because of the counts 

mixcr_qc %>% 
    ggplot(aes(x=visit, y = n_aligned, color = skin_type))+
    geom_line(aes(group=interaction(study_id, skin_type)), alpha = 0.3)+
    geom_boxplot()+
    ylim(c(0,5000)) +
    facet_wrap(~study_period, scales = "free_x")


# Do the diversity change over time?--------------------------------------------------------------

#repFilter(tra_immunarch, .method = "by.meta", .query = list(skin_type = include("LE")))$meta

#test <- repFilter(tra_immunarch, .method = "by.repertoire", .query = list(n_clonotypes = morethan(3)))

#div_chao <- repDiversity(test$data, "chao1")
#p2 <- vis(div_chao, .by = c("skin_type", "visit"), .meta = test$meta)

#Yes, seems like for LE skin,but not NL 

#===============================
#Plots
#===============================

#Total 
plt_log2CPM_skin_type <- 
ggplot(df, aes(x = skin_type, y = log2(CPM), color = study_period))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitterdodge(jitter.width = 0.1))

ggsave(paste0(fig_dir, "/plt_log2CPM_skin_type.png"), plt_log2CPM_skin_type, width = 8, height = 8, units = "in")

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

ggsave(paste0(fig_dir, "/plt_global_chains.png"), plt_global_chains, width = 8, height = 8, units = "in")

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



ggsave(paste0(fig_dir, "/plt_chaincomp.png"), plt_chaincomp, width = 8, height = 20, units = "in", bg = "white")
