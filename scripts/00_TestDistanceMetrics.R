## ---------------------------------------
##
## Script name: 00_OptimizeClustering.R
##
## Purpose of script: 
## Evaluate different distance metrics for heirarchical clustering
## across the different data sets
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


## -------------------
## -----------------------------------------------------------------------------
## Import the Data -------------------------------------------------------------
## -----------------------------------------------------------------------------

rna <- read_delim(paste0(tab_dir, "01_rna_filter.csv")) %>%
  column_to_rownames("gene")

cyto <- read_delim(paste0(tab_dir, "01_cytokine_clean.csv")) %>%
  column_to_rownames("sample") %>%
  filter(!if_any(everything(), is.na))

microbiome <- read_rds(paste0(rds_dir, "01_microbiome_filter_ps.rds"))
microbiome <- otu_table(microbiome)

nmf <- read_delim(paste0(tab_dir, "01_nmf_clean.csv")) %>%
  filter(!duplicated(Study_ID)) %>%
  column_to_rownames("Study_ID") %>% 
  filter(!if_any(everything(), is.na))

meta_samples <- read_delim(paste0(tab_dir, "01_meta_samples.csv"))

df_codinggenes <- read_delim(paste0(here::here(),"/data/20240214_CodingGenes.csv"))


## -----------------------------------------------------------------------------
## Import the Data -------------------------------------------------------------
## -----------------------------------------------------------------------------

rna <- read_delim(paste0(tab_dir, "01_rna_filter.csv")) %>%
  column_to_rownames("gene")

cyto <- read_delim(paste0(tab_dir, "01_cytokine_clean.csv")) %>%
  column_to_rownames("sample") %>%
  filter(!if_any(everything(), is.na)) %>%
  t()

microbiome <- read_rds(paste0(rds_dir, "01_microbiome_filter_ps.rds"))
microbiome <- otu_table(microbiome)

nmf <- read_delim(paste0(tab_dir, "01_nmf_clean.csv")) %>%
  filter(!duplicated(Study_ID)) %>%
  column_to_rownames("Study_ID") %>% 
  filter(!if_any(everything(), is.na)) %>%
  t()

meta_samples <- read_delim(paste0(tab_dir, "01_meta_samples.csv"))

df_codinggenes <- read_delim(paste0(here::here(),"/data/20240214_CodingGenes.csv"))

#-------------------------------------------------------------------------------
# Normalize data 
#-------------------------------------------------------------------------------

# For all data, try to keep samples as columns and features as rows 

# Normalize Data 

data_sets <- list(
"rna_norm" = calcNorm(rna, data_type = "rna"),
"microbiome_norm" = calcNorm(t(microbiome), data_type = "16S"), #t() because cols should be samples
"cyto_norm" = calcNorm(cyto, data_type = "cyto"),
"nmf_norm" = calcNorm(nmf, data_type = "nmf")
)


cors <- lapply(seq_along(data_sets), function(x){
  
  name <- names(data_sets)[x]
  df <- data_sets[[name]]
  
  #Pearson 
  corr_coeff <- cor(df, method = "pearson")
  cor_pearson <- as.dist(1-corr_coeff, upper = TRUE)
  
  #Euclidian
  euc_dist <- dist(t(df), "euclidean")
  
  #Canberra
  canb_dist <- dist(t(df), "canberra")
  
  #Cosine 
  cos_dist <- lsa::cosine(df)
  
  if(ncol(df)>20){labs=FALSE}
  else{labs = colnames(df)}
  
  #Run clustering 
  clust_pearson <- hclust(cor_pearson)
  clust_euc <- hclust(euc_dist)
  clust_canb <- hclust(canb_dist)
  clust_cos <- hclust(as.dist(cos_dist))
  
  png(paste0(fig_dir, paste0("00_DistanceMetricsHClust", name, ".png")), height = 10, width = 7, units = "in", res = 300)
  par(mfrow=c(4,1))
  plot(clust_pearson, labels = labs)
  plot(clust_euc, labels = labs)
  plot(clust_canb, labels = labs)
  plot(clust_cos, labels = labs)
  dev.off()

})









