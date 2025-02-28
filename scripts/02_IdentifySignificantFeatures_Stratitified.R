## ---------------------------------------
##
## Script name: 02_IdentifySignificantFeatures_Stratified.R
##
## Purpose of script:
## This will identify differential features by comparing
## LE vs NL at each period and then looking for shared
## DE features. This is rather than trying to do linear models
## for features over LE 1-5. 
## 
## Author: Blaine Fritz
##
## Date Created: 2024-04-30
##
## Email: bgfritz@sund.ku.dk
##
## -----------------------------------------------------------------------------
##
## Notes:
##   
##
## -----------------------------------------------------------------------------

#Setup

rm(list = ls())

# configure directories, load libraries and base functions
source(file.path(here::here(), "/scripts/00_config.R"))

## -----------------------------------------------------------------------------

# Import data ------------------------------------------------------------------

rna <- read_delim(file.path(tab_dir, "01_rna_preprocessed.csv")) %>% 
  column_to_rownames("gene")

micro <-  
  read_delim(file.path(tab_dir, "01_microbiome_preprocessed_otu_Genus.csv")) %>%
  column_to_rownames("sample") %>%
  t() #for clustering, columns should be samples

lipid <- 
  read_delim(file.path(tab_dir, "01_lipid_preprocessed.csv")) %>%
  column_to_rownames("feature") #Columns already samples

nmf <- 
  read_delim(file.path(tab_dir, "01_nmf_preprocessed.csv")) %>%
  column_to_rownames("Study_ID") %>%
  t() %>% data.frame()#for clustering, columns should be samples

cyto <- read_delim(file.path(tab_dir, "01_cyto_preprocessed.csv")) %>%
  column_to_rownames("sample") %>%
  t() %>% data.frame()#for clustering, columns should be samples

bracken <- read_delim(file.path(tab_dir, "01_bracken_preprocessed.csv")) %>%
  column_to_rownames("name")

meta <- 
  read_delim(file.path(tab_dir, "01_metadata_samples.csv")) %>%
  column_to_rownames("sample")


#-------------------------------------------------------------------------------
# Identify significant features 
#-------------------------------------------------------------------------------

sig_rna_all <- getSignificantFeatures(rna, meta, type = "rna", p_thresh = 0.05,
                                  lfc_thresh = 1.5, return_all_features = T, save_dds = T)

sig_rna <- lapply(sig_rna_all, function(x){ x %>% filter(padj < 0.05 & abs(log2FoldChange)>1)})

# Get only the genes 
flare <- c("Visit_01_LEvsNL", "Visit_02_LEvsNL", "Visit_03_LEvsNL",
           "Visit_04_LEvsNL", "Visit_05_LEvsNL")
treat <- c("Visit_06_LEvsNL", "Visit_07_LEvsNL", "Visit_08_LEvsNL",
           "Visit_09_LEvsNL", "Visit_10_LEvsNL")

sig_rna_feats <- lapply(sig_rna, function(x) x$feature)

# Get Flare and Treat Genes 
sig_rna_flare_feats <- sig_rna_feats[names(sig_rna_feats) %in% flare]
sig_rna_treat_feats <- sig_rna_feats[names(sig_rna_feats) %in% treat]

#Plot Venndiagram

plt_venn_rna <- plot_grid(
  ggplotify::as.ggplot(ggVennDiagram(sig_rna_flare_feats, force_upset = F)),
  ggplotify::as.ggplot(ggVennDiagram(sig_rna_treat_feats, force_upset = F))
)

#Format data for output 

df_sig_rna <- 
  sig_rna %>% 
  bind_rows(.id = "comparison") %>% 
  separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))

df_sig_rna_all <- 
  sig_rna_all %>% 
  bind_rows(.id = "comparison") %>% 
  separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))

#=============
# 16S 
#=============

sig_micro_all <- getSignificantFeatures(micro, meta, type = "micro", p_thresh = 0.05,
                                        lfc_thresh = 1.5, return_all_features = T, save_dds=T)

sig_micro <- lapply(sig_micro_all, function(x){x %>% filter(padj < 0.05 & abs(log2FoldChange)>1)})

sig_micro_feats <-  lapply(sig_micro, function(x) x$feature)

# Get Flare and Treat Taxa
sig_micro_flare_feats <- sig_micro_feats[names(sig_micro_feats) %in% flare]
sig_micro_treat_feats <- sig_micro_feats[names(sig_micro_feats) %in% treat]

plt_venn_micro <- plot_grid(
  ggplotify::as.ggplot(ggVennDiagram(sig_micro_flare_feats, force_upset = T)),
  ggplotify::as.ggplot(ggVennDiagram(sig_micro_treat_feats, force_upset = T))
)


df_sig_micro <- 
  sig_micro %>% 
  bind_rows(.id = "comparison") %>% 
  separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))


df_sig_micro_all <- 
  sig_micro_all %>% 
  bind_rows(.id = "comparison") %>% 
  separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))

#===============
# Lipid
#===============

#All features 

sig_lipid_all <- getSignificantFeatures(lipid, meta, type = "lipid", p_thresh = 0.05,
                                      lfc_thresh = 1.5, return_all_features = T)

sig_lipid <- lapply(sig_lipid_all, function(x){x %>% filter(padj < 0.05 & abs(estimate)>1)})

sig_lipid_feats <-  lapply(sig_lipid, function(x) x %>% pull(feature))

# Get Flare and Treat Taxa
sig_lipid_flare_feats <- sig_lipid_feats[grepl("0[1,3,5]",names(sig_lipid_feats))]
sig_lipid_treat_feats <- sig_lipid_feats[grepl("(06)|(08)|(10)",names(sig_lipid_feats))]

plt_venn_lipid <- plot_grid( #####POSSIBLE UPSET PLOTS WOULD BE BETTER FOR THIS!
  ggplotify::as.ggplot(ggVennDiagram(sig_lipid_flare_feats, force_upset = F)),
  ggplotify::as.ggplot(ggVennDiagram(sig_lipid_treat_feats, force_upset = F))
)


df_sig_lipid <- 
      bind_rows(sig_lipid, .id = "comparison") %>% 
      separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))

df_sig_lipid_all <- 
  sig_lipid_all %>% 
  bind_rows(.id = "comparison") %>% 
  separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))

# Lipid Species 

lipid_species <- 
  lipid %>% 
  rownames_to_column("feature") %>%
  pivot_longer(!feature, names_to = "sample", values_to = "pgul") %>%
  separate_wider_delim(sample, delim = "_", 
                       names = c(NA, "study_id", "visit", NA, "skin_type"), 
                       cols_remove = F) %>% 
  separate_wider_delim(feature, delim = " ", names = c("lipid_type", "subspecies"), too_few = "align_start") %>%
  group_by(sample) %>%
  summarize(
    sum_by_lipid_type = list(setNames(lapply(unique(lipid_type), function(lt) 
      sum(pgul[which(lipid_type == lt)])), unique(lipid_type)))
  ) %>%
  unnest_wider(sum_by_lipid_type) %>%
  filter(grepl("LE|NL", sample)) %>% 
  column_to_rownames("sample") %>% t() %>% data.frame()



sig_lipidSpecies_all <- getSignificantFeatures(lipid_species, meta, type = "lipid", p_thresh = 0.05,
                                        lfc_thresh = 0.5, return_all_features = T)

sig_lipidSpecies <- lapply(sig_lipidSpecies_all, function(x){x %>% filter(padj < 0.05 & abs(estimate)>0.5)})

sig_lipidSpecies_feats <-  lapply(sig_lipidSpecies, function(x) x %>% pull(feature))

# Get Flare and Treat Taxa
sig_lipidSpecies_flare_feats <- sig_lipidSpecies_feats[grepl("0[1,3,5]",names(sig_lipidSpecies_feats))]
sig_lipidSpecies_treat_feats <- sig_lipidSpecies_feats[grepl("(06)|(08)|(10)",names(sig_lipidSpecies_feats))]

plt_venn_lipidSpecies <- plot_grid( #####POSSIBLE UPSET PLOTS WOULD BE BETTER FOR THIS!
  ggplotify::as.ggplot(ggVennDiagram(sig_lipidSpecies_flare_feats, force_upset = F)),
  ggplotify::as.ggplot(ggVennDiagram(sig_lipidSpecies_treat_feats, force_upset = F))
)


df_sig_lipidSpecies <- 
  bind_rows(sig_lipidSpecies, .id = "comparison") %>% 
  separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))

df_sig_lipidSpecies_all <- 
  sig_lipidSpecies_all %>% 
  bind_rows(.id = "comparison") %>% 
  separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))


#====================
# CYTOKINE
#====================

sig_cyto_all <- getSignificantFeatures(cyto, meta, type = "cyto", p_thresh = 0.05,
                                      lfc_thresh = 1.5, return_all_features = T)

sig_cyto <- lapply(sig_cyto_all, function(x){x %>% filter(padj < 0.05 & abs(estimate)>1)})


sig_cyto_feats <-  lapply(sig_cyto, function(x) x %>% pull(feature))

sig_cyto_flare_feats <- sig_cyto_feats[grepl("0[1,3,5]",names(sig_cyto_feats))]
sig_cyto_treat_feats <- sig_cyto_feats[grepl("(06)|(08)|(10)",names(sig_cyto_feats))]

plt_venn_cyto <- plot_grid( #####POSSIBLE UPSET PLOTS WOULD BE BETTER FOR THIS!
  ggplotify::as.ggplot(ggVennDiagram(sig_cyto_flare_feats, force_upset = F)),
  ggplotify::as.ggplot(ggVennDiagram(sig_cyto_treat_feats, force_upset = F))
)


df_sig_cyto <- 
  bind_rows(sig_cyto, .id = "comparison") %>% 
  separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))

df_sig_cyto_all <- 
  sig_cyto_all %>% 
  bind_rows(.id = "comparison") %>% 
  separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))

#====================
# NMF
#====================

sig_nmf_all <- getSignificantFeatures(nmf, meta, type = "nmf", p_thresh = 0.05,
                                      lfc_thresh = 1.5, return_all_features = T)

################################################################################
#### IMPORTANT!!!!!!!!!!!!!! ###################################################
### ALL ESTIMATES ARE < 1. NEED TO DISCUSS THIS OR ACCOUNT SOMEHOW##############
################################################################################

sig_nmf <- lapply(sig_nmf_all, function(x){x %>% filter(padj < 0.05)}) 


sig_nmf_feats <-  lapply(sig_nmf, function(x) x %>% pull(feature))

sig_nmf_flare_feats <- sig_nmf_feats[grepl("0[1,3,5]",names(sig_nmf_feats))]
sig_nmf_treat_feats <- sig_nmf_feats[grepl("(06)|(08)|(10)",names(sig_nmf_feats))]

plt_venn_nmf <- plot_grid( #####POSSIBLE UPSET PLOTS WOULD BE BETTER FOR THIS!
  ggplotify::as.ggplot(ggVennDiagram(sig_nmf_flare_feats, force_upset = F)),
  ggplotify::as.ggplot(ggVennDiagram(sig_nmf_treat_feats, force_upset = F))
)


df_sig_nmf <- 
  bind_rows(sig_nmf, .id = "comparison") %>% 
  separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))

df_sig_nmf_all <- 
  sig_nmf_all %>% 
  bind_rows(.id = "comparison") %>% 
  separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))


#==========================
# Bracken 
#==========================

sig_bracken_all <- getSignificantFeatures(bracken, meta, type = "bracken", p_thresh = 0.05,
                                        lfc_thresh = 1.5, return_all_features = T, save_dds=T)

sig_bracken <- lapply(sig_bracken_all, function(x){x %>% filter(padj < 0.05 & abs(log2FoldChange)>1)})


sig_bracken_feats <-  lapply(sig_bracken, function(x) x %>% pull(feature))

# Get Flare and Treat Taxa
sig_bracken_flare_feats <- sig_bracken_feats[names(sig_bracken_feats) %in% 
                                               c("Visit_01_LEvsNL", "Visit_03_LEvsNL", "Visit_05_LEvsNL")]

sig_bracken_treat_feats <- sig_bracken_feats[names(sig_bracken_feats)  %in% 
                                               c("Visit_06_LEvsNL", "Visit_08_LEvsNL", "Visit_10_LEvsNL")]

plt_venn_bracken <- plot_grid( #####POSSIBLE UPSET PLOTS WOULD BE BETTER FOR THIS!
  ggplotify::as.ggplot(ggVennDiagram(sig_bracken_flare_feats, force_upset = F)),
  ggplotify::as.ggplot(ggVennDiagram(sig_bracken_treat_feats, force_upset = F))
)

df_sig_bracken <- 
  #lapply(sig_bracken, function(x) {x %>% rownames_to_column("feature") }) %>% 
  sig_bracken %>%
  bind_rows(.id = "comparison") %>% 
  separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))

df_sig_bracken_all <- 
  sig_bracken_all %>% 
  bind_rows(.id = "comparison") %>% 
  separate_wider_delim(comparison, "_", names = c(NA, "visit", "comparison"))

#==========================
# Export Results 
#==========================

write_csv(df_sig_rna, file.path(tab_dir, "02_SigFeatures_rna.csv"))
write_csv(df_sig_micro, file.path(tab_dir, "02_SigFeatures_micro.csv"))
write_csv(df_sig_cyto, file.path(tab_dir, "02_SigFeatures_cyto.csv"))
write_csv(df_sig_nmf, file.path(tab_dir, "02_SigFeatures_nmf.csv"))
write_csv(df_sig_lipid, file.path(tab_dir, "02_SigFeatures_lipid.csv"))
write_csv(df_sig_lipidSpecies, file.path(tab_dir, "02_SigFeatures_lipidSpecies.csv"))
write_csv(df_sig_bracken, file.path(tab_dir, "02_SigFeatures_bracken.csv"))

write_csv(df_sig_rna_all, file.path(tab_dir, "02_SigFeatures_rna_all.csv"))
write_csv(df_sig_micro_all, file.path(tab_dir, "02_SigFeatures_micro_all.csv"))
write_csv(df_sig_cyto_all, file.path(tab_dir, "02_SigFeatures_cyto_all.csv"))
write_csv(df_sig_nmf_all, file.path(tab_dir, "02_SigFeatures_nmf_all.csv"))
write_csv(df_sig_lipid_all, file.path(tab_dir, "02_SigFeatures_lipid_all.csv"))
write_csv(df_sig_lipidSpecies, file.path(tab_dir, "02_SigFeatures_lipidSpecies_all.csv"))
write_csv(df_sig_bracken_all, file.path(tab_dir, "02_SigFeatures_bracken_all.csv"))

#TEMP FIGURES 

ggsave(file.path(fig_dir, "02_plt_venn_rna.png"), plt_venn_rna)
ggsave(file.path(fig_dir, "02_plt_venn_micro.png"), plt_venn_micro)
ggsave(file.path(fig_dir, "02_plt_venn_cyto.png"), plt_venn_cyto)
ggsave(file.path(fig_dir, "02_plt_venn_nmf.png"), plt_venn_nmf)
ggsave(file.path(fig_dir, "02_plt_venn_lipid.png"), plt_venn_lipid)
ggsave(file.path(fig_dir, "02_plt_venn_bracken.png"), plt_venn_bracken)
