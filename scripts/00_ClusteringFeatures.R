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


rna <- importData(paste0(tab_dir, "01_rna_filter.csv"), data_type = "rna")
cyto <- importData(paste0(tab_dir, "01_cytokine_clean.csv"), data_type = "cyto")
microbiome <- importData(paste0(rds_dir, "01_microbiome_filter_ps.rds"), data_type = "microbiome")
nmf <- importData(paste0(tab_dir, "01_nmf_clean.csv"), data_type = "nmf")
meta_samples <- importData(paste0(tab_dir, "01_meta_samples.csv"), data_type = "metadata")

#Import the coding genes

df_codinggenes <- read_delim(paste0(here::here(),"/data/20240214_CodingGenes.csv"))


#-------------------------------------------------------------------------------
# Normalize and Scale the Data
#-------------------------------------------------------------------------------

rna_norm <- NormalizeAndScale(rna, data_type = "rna", remove_low_var = T, 
                              var_thresh = 0.2, scale_rna_microbiome_features = T)

microbiome_norm <- NormalizeAndScale(microbiome, data_type = "microbiome") #Do we need to scale this?
cyto_norm <-  NormalizeAndScale(cyto, data_type = "cyto")
nmf_norm <-  NormalizeAndScale(nmf, data_type = "nmf")


#-------------------------------------------------------------------------------
# Cluster Features across all data types  
#-------------------------------------------------------------------------------


#Make a list with all the data types 

data_list <- list(
  "rna" = rna_norm,
  "micro" = microbiome_norm,
  "nmf" = nmf_norm, 
  "cyto" = cyto_norm)

#Combine them all - only including samples examined with all methods

df_combined <- combineAllData(data_list, complete_cases=T)

#Run K-means

kmeans_combined <- runFeatureKmeans(df_combined, n_clust = 3, conditions = c("LE", "NL"), collapse_day=T) #doesn't include SK for now 


#Plot 

plt_combinedKmeans <- kmeans_combined %>%
  pivot_longer(starts_with("Day"), 
               names_to = "Day", 
               values_to = "normalized_value") %>%
  ggplot(aes(x=Day, y = normalized_value))+
  geom_line(alpha = 0.01, linewidth = 0.1, aes(group=feature))+
  geom_boxplot(width = 0.2, outlier.shape=NA, alpha = 0.9)+
  facet_wrap(~condition+cluster, ncol = 3)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  labs(title="K-Means Clustering of All data",
       x = "Normalized and Scaled Value"
  )

ggsave("./scratch/00_KmeansAllFeatures.png", plt_combinedKmeans, bg = "white")

# Summarize how many features from each group are in each cluster


df_kmeans_summary <-
  kmeans_combined %>%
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

