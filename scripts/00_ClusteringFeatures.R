## ---------------------------------------
##
## Script name: 00_ClusteringFeatures.R
##
## Purpose of script: 
## Cluster the different data sets by features 
##
## Author: Blaine Fritz
##
## Date Created: 2024-03-05
##
## Email: bgfritz@sund.ku.dk
##
## ---------------------------------------
##
## Notes:
##   
##
## ----------------------------------------
## Setup -----------------------------------------------------------------------

## Clear workspace -------------------------------------------------------------
rm(list = ls())

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

## Check that output directories exist and, if not, create them ----------------

checkOutputDir()


## -----------------------------------------------------------------------------
## Import the Data -------------------------------------------------------------
## -----------------------------------------------------------------------------


rna <- read_delim(paste0(tab_dir, "01_rna_preprocessed.csv"))

microbiome_genus <- 
  read_delim(paste0(tab_dir, "01_microbiome_preprocessed_otu_Genus.csv")) %>%
  column_to_rownames("sample") %>%
  t() #for clustering, columns should be samples

microbiome_species <- 
  read_delim(paste0(tab_dir, "01_microbiome_preprocessed_otu_Species.csv")) %>%
  column_to_rownames("sample") %>%
  t() #for clustering, columns should be samples

nmf <- 
  read_delim(paste0(tab_dir, "01_nmf_preprocessed.csv")) %>%
  column_to_rownames("Study_ID") %>%
  t() #for clustering, columns should be samples

cyto <- read_delim(paste0(tab_dir, "01_cyto.csv")) %>%
  column_to_rownames("sample") %>%
  t() #for clustering, columns should be samples


#Import the coding genes

df_codinggenes <- read_delim(paste0(here::here(),"/data/20240214_CodingGenes.csv"))


#-------------------------------------------------------------------------------
# Normalize the RNA-seq and Microbiome data sets 
# (NMF and cyto don't need normalization)
#-------------------------------------------------------------------------------

rna_norm <- NormalizeData(rna, data_type = "rna", remove_low_var = T, 
                              var_thresh = 0.2)

microbiome_norm_genus <- NormalizeData(microbiome_genus, data_type = "microbiome") 
microbiome_norm_species <- NormalizeData(microbiome_species, data_type = "microbiome") 

#-------------------------------------------------------------------------------
# Combine all data sets together and scale
#-------------------------------------------------------------------------------

# Make a list with all the data types 

data_list <- list(
  "rna" = rna_norm,
  "micro" = microbiome_norm_genus,
  "nmf" = nmf, 
  "cyto" = cyto)



# Combine all of the data for k-means

data_list_le <- FilterByCondition(data_list, condition="LE")
data_list_nl <- FilterByCondition(data_list, condition="NL")
data_list_sk <- FilterByCondition(data_list, condition="SK")


# Collapse By Day 

data_list_le_day <- lapply(data_list_le, calculate_daily_means)
data_list_nl_day <- lapply(data_list_nl, calculate_daily_means)

#Combine and Scale
shared_days <- c("Day_01", "Day_03", "Day_05", "Day_06", "Day_08", "Day_10")
  
df_le_day <- 
  lapply(data_list_le_day, function(x) { x[,shared_days]}) %>%
  bind_rows() %>%
  t() %>% scale() %>% t()

df_nl_day <- 
  lapply(data_list_nl_day, function(x) { x[,shared_days]}) %>%
  bind_rows() %>%
  t() %>% scale() %>% t()


#-------------------------------------------------------------------------------
# Cluster Features across all data types  
#-------------------------------------------------------------------------------


le_day_kmeans <- runFeatureKmeans(df_le_day, n_clust=6)


#Run K-means

# kmeans_combined <- runFeatureKmeans(
#   df_combined[,grepl("TM_[0-9]+_",colnames(df_combined))], #Don't include patient ID's with "R" (controls)
#   n_clust = 3, conditions = c("LE", "NL"), collapse_day=T) 
# 

#Plot 

plt_combinedKmeans <- le_day_kmeans %>%
  pivot_longer(starts_with("Day"), 
               names_to = "Day", 
               values_to = "normalized_value") %>%
  ggplot(aes(x=Day, y = normalized_value))+
  geom_line(alpha = 0.01, linewidth = 0.1, aes(group=feature))+
  geom_boxplot(width = 0.2, outlier.shape=NA, alpha = 0.9)+
  facet_wrap(~cluster, nrow = 3)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  labs(title="K-Means Clustering of All data",
       x = "Normalized and Scaled Value"
  )

ggsave("./scratch/00_KmeansAllFeatures.png", plt_combinedKmeans, bg = "white")

# Summarize how many features from each group are in each cluster


df_kmeans_summary <-
  le_day_kmeans %>%
  mutate("method" = 
           case_when(feature %in% rownames(rna) ~ "RNA",
                     feature %in% rownames(microbiome) ~ "16S",
                     feature %in% rownames(nmf) ~ "NMF",
                     feature %in% rownames(cyto) ~ "CYTO")) %>% 
  select(condition, feature, method, cluster) %>%
  distinct() %>%
  group_by(condition, cluster, method) %>%
  tally()


write_rds(df_kmeans_summary, "./scratch/df_kmeans_summary.rds")


#===========================================================
# I spent a lot of time on the below, but might not need it
#===========================================================










#-------------------------------------------------------------------------------
# Run K-means Clustering on the Mean Normalized Value of each Feature
#-------------------------------------------------------------------------------

kmeans_day <- list(
  "rna" = runFeatureKmeans(rna_norm, n_clust = 3, conditions = c("LE", "NL"), collapse_day=T, seed = project_seed),
  "cyto" = runFeatureKmeans(cyto_norm, n_clust = 3, conditions = c("LE", "NL"), collapse_day=T, seed = project_seed),
  "nmf" = runFeatureKmeans(nmf_norm, n_clust = 3, conditions = c("LE", "NL"), collapse_day=T, seed = project_seed),
  "micro" = runFeatureKmeans(microbiome_norm, n_clust = 3, conditions = c("LE", "NL"), collapse_day=T, seed = project_seed)
)


plt_rna <- plotKmeansDay(kmeans_day[["rna"]])+
  facet_wrap(~condition+cluster)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  labs(title="K-Means Clustering of RNA data",
       y = "Normalized and Scaled Mean RNA Expression",
       x = "Study Day"
  )

plt_microbiome <- plotKmeansDay(kmeans_day[["micro"]])+
  facet_wrap(~condition+cluster)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  labs(title="K-Means Clustering of Microbiome data",
       y = "Normalized and Scaled Mean RNA Expression",
       x = "Study Day"
  )

plt_nmf <- plotKmeansDay(kmeans_day[["nmf"]])+
  facet_wrap(~condition+cluster)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  labs(title="K-Means Clustering of NMF data",
       y = "Scaled Mean NMF Level",
       x = "Study Day"
  )

plt_cyto <- plotKmeansDay(kmeans_day[["cyto"]])+
  facet_wrap(~condition+cluster)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  labs(title="K-Means Clustering of Cytokine data",
       y = "Scaled Mean Cytokine Protein Level",
       x = "Study Day"
  )


ggsave("./scratch/00_kmeans_DailyMean_RNA.png", plt_rna, height = 8, width = 8, units = "in", bg = "white")
ggsave("./scratch/00_kmeans_DailyMean_MICRO.png", plt_microbiome, height = 8, width = 8, units = "in", bg = "white")
ggsave("./scratch/00_kmeans_DailyMean_NMF.png", plt_nmf, height = 8, width = 8, units = "in", bg = "white")
ggsave("./scratch/00_kmeans_DailyMean_CYTO.png", plt_cyto, height = 6, width = 8, units = "in", bg = "white")



#-------------------------------------------------------------------------------
# For each feature - Cluster and plot normalize values by sample  
#-------------------------------------------------------------------------------


# Plot all features by day - Going to try to do this in a smarter way 


kmeans_chronological <- list(
  "rna" = runFeatureKmeans(rna_norm, n_clust = 3, conditions = c("LE", "NL"), collapse_day=F, order_by_day = T, seed = project_seed),
  "cyto" = runFeatureKmeans(cyto_norm, n_clust = 3, conditions = c("LE", "NL"), collapse_day=F, order_by_day = T, seed = project_seed),
  "nmf" = runFeatureKmeans(nmf_norm, n_clust = 3, conditions = c("LE", "NL"), collapse_day=F, order_by_day = T, seed = project_seed),
  "micro" = runFeatureKmeans(microbiome_norm, n_clust = 3, conditions = c("LE", "NL"), collapse_day=F, order_by_day = T, seed = project_seed)
)

lapply(c("rna", "cyto", "nmf", "micro"), function(x){
  plt<-
  plotKmeansChrono(kmeans_chronological[[x]])+
    facet_wrap(~condition+cluster, nrow = 6)+
    theme(axis.text.x = element_blank())
  
  ggsave(paste0("./scratch/test_AllFeaturesvTime_", x, ".png"), plt,
         height = 10, width = 10, units = "in", bg = "white")
  
})

