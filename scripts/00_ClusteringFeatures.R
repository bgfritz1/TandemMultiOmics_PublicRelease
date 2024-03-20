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

# NOTE: Format with features as rows and samples as columns (except metadata)

rna <- read_delim(paste0(tab_dir, "01_rna_filter.csv")) %>%
  column_to_rownames("gene")

cyto <- read_delim(paste0(tab_dir, "01_cytokine_clean.csv")) %>%
  column_to_rownames("sample") %>%
  filter(!if_any(everything(), is.na)) %>%
  t()

microbiome <- read_rds(paste0(rds_dir, "01_microbiome_filter_ps.rds"))
microbiome <- otu_table(microbiome) %>% t()

nmf <- read_delim(paste0(tab_dir, "01_nmf_clean.csv")) %>%
  filter(!duplicated(Study_ID)) %>%
  column_to_rownames("Study_ID") %>% 
  filter(!if_any(everything(), is.na)) %>%
  t()

meta_samples <- read_delim(paste0(tab_dir, "01_meta_samples.csv"))

df_codinggenes <- read_delim(paste0(here::here(),"/data/20240214_CodingGenes.csv"))

#-------------------------------------------------------------------------------
# Create Sample Lists for subsetting 
#-------------------------------------------------------------------------------

le_samples <- 
  lapply(list(colnames(rna),
              colnames(cyto),
              colnames(microbiome),
              colnames(nmf)),
        function(x){
          meta <-getMetadata(x)
          return(meta$sample[meta$skin_type=="LE"])}) %>% 
  unlist()

nl_samples <- 
  lapply(list(colnames(rna),
              colnames(cyto),
              colnames(microbiome),
              colnames(nmf)),
         function(x){
           meta <-getMetadata(x)
           return(meta$sample[meta$skin_type=="NL"])}) %>% 
  unlist()


#-------------------------------------------------------------------------------



#-------------------------------------------------------------------------------
# Normalize data 
#-------------------------------------------------------------------------------

# Normalize Data 

rna_norm <- calcNorm(rna, data_type = "rna", remove_low_var=T, var_thresh = 0.2)
microbiome_norm <- calcNorm(microbiome, data_type = "16S")
#calcNorm scales features for NMF and CYTO
cyto_norm <- calcNorm(cyto, data_type = "cyto") 
nmf_norm <- calcNorm(nmf, data_type = "nmf")

#Normalize Features

rna_norm_scale <- 
  t(rna_norm) %>%
  scale() %>%
  t()


microbiome_norm_scale <- 
  t(microbiome_norm) %>%
  scale() %>%
  t()

#-------------------------------------------------------------------------------
# For each feature - calculate mean across day, cluster, and plot  
#-------------------------------------------------------------------------------

RNAclust_day <- 
  lapply(list(
    rna_norm_scale[,colnames(rna_norm_scale) %in% le_samples],
    rna_norm_scale[,colnames(rna_norm_scale) %in% nl_samples],
    microbiome_norm_scale[,colnames(microbiome_norm_scale) %in% le_samples],
    microbiome_norm_scale[,colnames(microbiome_norm_scale) %in% nl_samples]
  ), function(x){
    set.seed(498)
    PlotClustersByDay(x, n_clust = 3)
  })



ggsave("./scratch/test_PostscaleClusters_RNA_LE.png",RNAclust_day[[1]]+ylim(-2,2), height = 5, width = 10, units = "in", bg = "white")
ggsave("./scratch/test_PostscaleClusters_RNA_NL.png",RNAclust_day[[2]]+ylim(-2,2), height = 5, width = 10, units = "in", bg = "white")
ggsave("./scratch/test_PostscaleClusters_MICRO_LE.png",RNAclust_day[[3]]+ylim(-2,2), height = 5, width = 10, units = "in", bg = "white")
ggsave("./scratch/test_PostscaleClusters_MICRO_NL.png",RNAclust_day[[4]]+ylim(-2,2), height = 5, width = 10, units = "in", bg = "white")

# Not sure why I can't reproduce these results, which appeared to have larger effects 
# and the weird high expressions on day 10 ....maybe something with the 
# relationship between the scaling and the subsetting?

#-------------------------------------------------------------------------------
# For each feature - Cluster and plot normalize values by sample  
#-------------------------------------------------------------------------------


# Plot all features by day - Going to try to do this in a smarter way 

plotAllFeaturesByDay <- function(norm_scaled_data, n_clust){
  #Order all samples by day
  samples <- colnames(norm_scaled_data)
  sample_day <- paste0("Day_", gsub(".*-(\\d+)-.*", "\\1", samples))
 
  df <- norm_scaled_data[,samples[order(sample_day)]]
  
  k.res <- kmeans(df, centers=n_clust)
  k.clusters <- data.frame(gene = k.res$cluster %>% names,
                           cluster = k.res$cluster %>% as.factor)
  
  print(head(k.clusters))
  
  plt_data<-
    left_join(data.frame(df) %>% rownames_to_column("gene"), k.clusters, by = "gene") %>%
    pivot_longer(starts_with("TM"), names_to = "Sample", values_to = "normalized_value")

  ggplot(plt_data, aes(x=Sample, y = normalized_value))+
    geom_boxplot(width = 0.5, outlier.shape = NA)+
    #geom_point(alpha = 0.5)+
    facet_wrap(~cluster, nrow=n_clust)

}

plt_kmeans_features <- 
plotAllFeaturesByDay(rna_norm_scale[,colnames(rna_norm_scale) %in% le_samples], n_clust = 3)+
  theme(axis.text.x = element_blank())
  


ggsave("./scratch/00_plt_allFeatClust.png", plt_kmeans_features, width = 15, height = 6, units = "in", bg = "white")





#===============================================================================
#
# Working below 
#
#===============================================================================

#Combine all data and normalize again 

CombineAllData <- function(data_list, n_complete_thresh){

  #Get samples where each patient has 48 samples (complete)
  complete_cases <- 
      lapply(data_list, function(x){getMetadata(colnames(x))}) %>%
      bind_rows() %>%
      filter(visit %in% c("01","03","05","06","08","10") & skin_type %in% c("LE")) %>%
      group_by(study_id) %>%
      mutate(n = n_distinct(sample)) %>%
      filter(n == n_complete_thresh) %>%
      pull(sample)

  
  #Filter only complete cases in each data set 
  df <- lapply(data_list, function(x){
    out = x[,colnames(x) %in% complete_cases]
    names <- gsub("(RNA|16S|CYTO|NMF)-", "", colnames(out))
    colnames(out) <- names
    
    #Filter low var features
    out <- remove_low_variance(out, threshold = 0.2)
    
    #Only include variable features
    
    data.frame(out, check.names = F)
  })
  
  
  return(df)
 
}
  
df_combined <- 
  CombineAllData(list(rna_norm, microbiome_norm, cyto_norm, nmf_norm), n_complete_thresh = 18) %>% 
  bind_rows()


#Scale the data so all features are on a similar scale 

df_combined_varFilt_scaled <- t(scale(t(df_combined)))

# ADD::Prune out highly correlated features within each omics source?


#-------------------------------------------------------------------------------
# Cluster Data 
#-------------------------------------------------------------------------------

test <- makeHeatmap(df_combined_varFilt_scaled, main = "test", name = "test")

png(paste0(fig_dir, "00_heatmap_CombinedFeaturesSamples.png"), height = 10, width = 10, units = "in", res = 300)
draw(test)
dev.off()


