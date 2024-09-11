## ---------------------------------------
##
## Script name: 00_ClusteringFeatures.R
##
## Purpose of script: 
## Cluster the different data sets by features 
## 
## 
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

microbiome <- 
  read_delim(paste0(tab_dir, "01_microbiome_preprocessed_otu.csv")) %>%
  column_to_rownames("sample") %>%
  t() #for clustering, columns should be samples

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

cyto <- read_delim(paste0(tab_dir, "01_cyto_preprocessed.csv")) %>%
  column_to_rownames("sample") %>%
  t() #for clustering, columns should be samples

lipid <- read_delim(paste0(tab_dir, "01_lipid_preprocessed.csv")) %>%
  column_to_rownames("feature") #columns are samples


#Import the coding genes and taxa names 

df_gene_info <- read_delim(paste0(here::here(),"/data/20240522_AllGenes.csv"))

df_taxa <- 
  read_delim(paste0(here::here(),"/results/generated_data/01_microbiome_preprocessed_taxa.csv"))

df_feature_info <- 
  df_gene_info %>% 
  select(feature = ensembl_gene_id, name = external_gene_name) %>%
  bind_rows(df_taxa %>% 
              mutate(name = paste0(Genus, " ", Species)) %>% 
              select(feature = ASV, name))

#Import significant features

sig_features <-
  read_delim(paste0(tab_dir, "00_significant_features.csv")) %>%
  dplyr::select(study_period, feature) %>%
  distinct() #remove dups

sig_features_combinedpval <- 
  read_delim(paste0(tab_dir, "00_df_pvals.csv")) %>% 
  filter(combined_padj < 0.05)

#-------------------------------------------------------------------------------
# Combine all data sets and run hclust
#-------------------------------------------------------------------------------

# Make a list with all the data types 

data_list <- list(
  "rna" = NormalizeData(rna, data_type = "rna"),
  "micro" = NormalizeData(microbiome, data_type = "microbiome"),
  "lipid" = scale(lipid),
  "nmf" = log2(nmf), 
  "cyto" = log2(cyto))

# Filter to only include LE samples 

data_list_le <- lapply(data_list, function(x) x[,grepl("TM_[0-9]{2}_[0-1][0,1,3,5,6,8]_.*_LE", colnames(x))])
data_list_le_flare <- lapply(data_list, function(x) x[,grepl("TM_[0-9]{2}_0[1,3,5]+_.*_LE", colnames(x))])
data_list_le_treat <- lapply(data_list, function(x) x[,grepl("TM_[0-9]{2}_[0-1][6,8,0]+_.*_LE", colnames(x))])

# Run hclust 

hclust_le <- run_hclust(data_list = data_list_le, features = sig_features_combinedpval$feature)

hclust_le_flare <- 
  run_hclust(data_list = data_list_le_flare,
             features = sig_features$feature[sig_features$study_period=="flare"])

hclust_le_treat <- 
  run_hclust(data_list = data_list_le_treat, 
             features = sig_features$feature[sig_features$study_period=="treat"])

hclust_le_full_flarefeats <-   run_hclust(data_list = data_list_le, 
                                          features = sig_features$feature[sig_features$study_period=="flare"])


# Check out the Dendograms 

plt_dend_le <- PlotDendogram(hclust_le)
plt_dend_le_flare <- PlotDendogram(hclust_le_flare)
plt_dend_le_treat <- PlotDendogram(hclust_le_treat)
plt_dend_le_full_flarefeats <- PlotDendogram(hclust_le_full_flarefeats)

plt_hist <-
cowplot::plot_grid(
  plt_dend_le, 
  plt_dend_le_full_flarefeats,
  plt_dend_le_flare, 
  plt_dend_le_treat, nrow = 3,
  labels = c("A. Lesional - Flare + Treatment",
             "A. Lesional - Flare + Treatment (Flare Features)",
             "B. Lesional - Flare Only",
             "C. Lesional - Treatment Only"),
  hjust = 0)


ggsave("scratch/plt_hist.png", plt_hist, height = 8, width = 10)


#-------------------------------------------------------------------------------
# Run Clustering on the data sets
#-------------------------------------------------------------------------------

le_clust <- cutree(hclust_le, k = 4)
le_flare_clust <- cutree(hclust_le_flare, k = 4)
le_treat_clust <- cutree(hclust_le_treat, k = 4)
le_clust_flarefeats <- cutree(hclust_le_full_flarefeats, k = 3)



plt_le_clust_expression <- 
lapply(data_list_le, calculate_daily_means) %>%
  bind_rows() %>% t() %>% scale(scale=F) %>% t() %>% as.data.frame() %>%
  rownames_to_column("feature") %>%
  filter(feature %in% sig_features_combinedpval$feature) %>% 
  left_join(data.frame("feature" = names(le_clust), "cluster" = le_clust),
            by = "feature") %>% 
  pivot_longer(c(-cluster, -feature), names_to = "Day", values_to = "norm_val") %>%
  ggplot(aes(x=Day, y = norm_val, group = feature, color = factor(cluster))) +
  geom_line(alpha = 0.3)+
  facet_grid(~cluster)+
  theme(axis.text.x = element_text(angle = 90))


plt_le_clust_expression_noscale<- 
  lapply(data_list_le, calculate_daily_means) %>%
  bind_rows() %>%
  rownames_to_column("feature") %>%
  filter(feature %in% sig_features_combinedpval$feature) %>% 
  left_join(data.frame("feature" = names(le_clust), "cluster" = le_clust),
            by = "feature") %>% 
  pivot_longer(c(-cluster, -feature), names_to = "Day", values_to = "norm_val") %>%
  ggplot(aes(x=Day, y = norm_val, group = feature, color = factor(cluster))) +
  geom_line(alpha = 0.3)+
  facet_grid(~cluster)+
  theme(axis.text.x = element_text(angle = 90))



plt_combined_vals<-
cowplot::plot_grid(plt_le_clust_expression_noscale, 
                   plt_le_clust_expression, 
                   nrow = 2, labels = c("A. Not Scaled", "B. Scaled and Centered"))


ggsave("scratch/00_plt_combined_vals.png", plt_combined_vals, bg = "white")


#Cluster across entire period, but using signif genes from flare period 



plt_le_flaregenes_clust_expression <- 
  lapply(data_list_le, calculate_daily_means) %>%
  bind_rows() %>% t() %>% scale() %>% t() %>% as.data.frame() %>%
  rownames_to_column("feature") %>%
  filter(feature %in% sig_features$feature[sig_features$study_period=="flare"]) %>% 
  left_join(data.frame("feature" = names(le_clust_flarefeats), "cluster" = le_clust_flarefeats),
            by = "feature") %>% 
  mutate(cluster = paste0("Cluster ", cluster)) %>%
  pivot_longer(c(-cluster, -feature), names_to = "Day", values_to = "norm_val") %>%
  mutate(Day = gsub("Day_", " ", Day)) %>%
  ggplot(aes(x = Day, y = norm_val, group = feature, color = factor(cluster))) +
  geom_line(alpha = 0.1, linewidth = 0.7) +  # Adjust line transparency and size
  geom_vline(xintercept = 3.5, linetype = "dashed")+
  geom_smooth(aes(group = cluster), method = "loess", se = FALSE, size = 1) +
  facet_grid(~cluster) +
  theme(
    axis.text.x = element_markdown(hjust = 1, angle = 60, size = 12),
    strip.background = element_blank(),  # Remove background from facet labels
    strip.text.x = element_text(size = 12, face = "bold"),  # Bold and enlarge facet labels
    legend.position="none"
  ) +
  ylim(-4, 4) +
  labs(
    x = "Study Day",  # Correct label for x-axis
    y = "Normalized Value",  # Correct label for y-axis
    color = "Cluster"
  )

plt_le_flaregenes_clust_expression 

ggsave("scratch/plt_SigFlare_Fullperiod.svg", plt_le_flaregenes_clust_expression,
       width = 20, height = 9, units = "cm")



# Extract top features from each cluster 

feature_pval<- 
  read_delim(paste0(tab_dir, "00_df_pvals.csv")) 

tbl_cluster_features <- 
  sig_features %>%
    filter(study_period == "flare") %>% 
    left_join(data.frame("feature" = names(le_clust_flarefeats), "cluster" = le_clust_flarefeats),
                        by = "feature") %>%
    left_join(df_feature_info, by = "feature") %>% 
    left_join(read_delim(paste0(tab_dir, "00_df_pvals.csv")) %>% select(feature,type,p_flare))

tbl_cluster_features_top5 <-
  tbl_cluster_features %>% 
    filter(study_period == "flare") %>%
    group_by(cluster) %>%
    select(cluster, feature, name, p_flare) %>% 
    slice_min(p_flare, n = 5)
    
    
  
# Export Cluster Data 

clust_features_out <- tibble(feature = names(le_clust_flarefeats),
                             cluster = le_clust_flarefeats)

write_csv(clust_features_out, paste0(tab_dir, "00_clust_features.csv"))

#-------------------------------------------------------------------------------
# Diagnostic plots
#-------------------------------------------------------------------------------

# data_list <- list(
#   "rna" = rna,
#   "micro" = microbiome,
#   "lipid" = lipid,
#   "nmf" = nmf,
#   "cyto" = cyto
# )
# 
# data_list_fixedIDs<-
# lapply(data_list, function(x){
#   df <- data.frame(x) 
#   colnames(df) <- gsub("_(NMF|RNA|LIPID|NMF|16S|CYTO)", "", colnames(df))
#   return(df)
# })
# 
# 
# #Count the observations 
# shared_cols1 <- lapply(data_list_fixedIDs, colnames) %>% unlist() #Get all sample names
# shared_cols2 <- table(shared_cols1) #Count how many times each one is found  
# new_colnames <- names(shared_cols2)[shared_cols2==5] #Select only those found 5 times (i.e. in every data set)
# 
# 
# concat_alldata_shared <- lapply(data_list_fixedIDs, function(x){
#   df_shared <- x[,c(new_colnames)]
#   return(df_shared)
# }) %>% bind_rows()
# 
# 
# 
# #Plot a PCA 
# test <- 
# as.matrix(concat_alldata_shared)
# 
# #How many not finite?
# sum(rowSums(!is.finite(test))>0)
# 
# test2 <- test[!rowSums(!is.finite(test))>0,]
# 
# test3<-
# PCAtools::pca(t(test2),center = F, scale=F)
# 
# biplot(test3)
