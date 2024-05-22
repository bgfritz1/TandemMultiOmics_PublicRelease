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


#Import the coding genes

df_codinggenes <- read_delim(paste0(here::here(),"/data/20240214_CodingGenes.csv"))

#Import significant features

sig_features <- 
  read_delim(paste0(tab_dir, "00_significant_features.csv")) %>%
  dplyr::select(study_period, feature) %>% 
  distinct() #remove dups 


#-------------------------------------------------------------------------------
# Combine all data sets and cluster
#-------------------------------------------------------------------------------

# Make a list with all the data types 

data_list <- list(
  "rna" = NormalizeData(rna, data_type = "rna"),
  "micro" = NormalizeData(microbiome, data_type = "microbiome"),
  "nmf" = log2(nmf), 
  "cyto" = log2(cyto))

# Calculate daily means 

data_list_daily <- lapply(data_list, calculate_daily_means)

# Filter to only include LE samples 

data_list_le <- lapply(data_list, function(x) x[,grepl("TM_[0-9]+_[0-1][0,1,3,5,6,8]_.*_LE", colnames(x))])
data_list_le_flare <- lapply(data_list, function(x) x[,grepl("TM_[0-9]+_0[1,3,5]+_.*_LE", colnames(x))])
data_list_le_treat <- lapply(data_list, function(x) x[,grepl("TM_[0-9]+_[0-1][6,8,0]+_.*_LE", colnames(x))])

# Run hclust 

hclust_le <- run_hclust(data_list = data_list_le, features = sig_features$feature)

hclust_le_flare <- 
  run_hclust(data_list = data_list_le_flare,
             features = sig_features$feature[sig_features$study_period=="flare"])

hclust_le_treat <- 
  run_hclust(data_list = data_list_le_treat, 
             features = sig_features$feature[sig_features$study_period=="treat"])


# Check out the Dendograms 

plt_dend_le <- PlotDendogram(hclust_le)
plt_dend_le_flare <- PlotDendogram(hclust_le_flare)
plt_dend_le_treat <- PlotDendogram(hclust_le_treat)

cowplot::plot_grid(plt_dend_le, plt_dend_le_flare, plt_dend_le_treat, nrow = 3)


# Calculate the clusters 



#Summary Plot 

plt_feature_clusters<-
 data.frame(data_comb_le_de) %>% 
  rownames_to_column("feature") %>%
  left_join(df_clusters, by = "feature") %>%
  pivot_longer(c(-cluster, -feature), names_to = "Day", values_to = "norm_val") %>% 
  ggplot(aes(x=Day, y = norm_val, group = feature, color = factor(cluster))) +
  geom_line(alpha = 0.3)+
  facet_grid(~cluster)+
  theme(axis.text.x = element_text(angle = 90))

plt_feature_clusters



# Plot features per cluster

data_comb_le_de %>% 
rownames_to_column("feature") %>%
  left_join(df_clusters, by = "feature") %>%
  left_join(sig_features, by = "feature") %>% 
  pivot_longer(starts_with("Day"), names_to = "Day", values_to = "norm_val") %>% 
  group_by(cluster) %>% 
  mutate("total_features" = length(unique(feature))) %>%
  group_by(cluster, group) %>%
  mutate(n = length(unique(feature))) %>% 
  select(cluster, group, n, total_features) %>% 
  distinct() %>%
  mutate("rel_abund" = n/total_features*100) %>%
  ggplot(aes(x=cluster, y = rel_abund, fill = group)) +
  geom_bar(stat="identity")+
  theme(axis.text.x = element_text(angle = 90))


# Heatmap 
  

ggsave(paste0(fig_dir, "00_plt_dendo.png"), p2, height = 8, width = 15, bg = "white")
ggsave(paste0(fig_dir, "00_plt_dendexpr.png"),plt_feature_clusters, height = 8, width = 12, bg = "white")


#===============================================================================
# OLD below - May not keep!
#===============================================================================

# Commenting out for now

# #-------------------------------------------------------------------------------
# # Cluster longitudinal features 
# #-------------------------------------------------------------------------------
# 
# 
# res_kmeans <- list(
#   "le_fulldays" = runFeatureKmeans(df_le_fulldays, n_clust=2, seed = project_seed),
#   "le_flaredays"= runFeatureKmeans(df_le_flaredays, n_clust=2, seed = project_seed),
#   "nl_fulldays" =  runFeatureKmeans(df_nl_fulldays, n_clust=2, seed = project_seed),
#   "nl_flaredays" =  runFeatureKmeans(df_nl_flaredays, n_clust=2, seed = project_seed)
# ) %>% bind_rows(.id = "group") 
# 
# # Summarize how many features from each group are in each cluster
# 
# df_kmeans_summary <-
#   res_kmeans %>%
#   pivot_longer(starts_with("Day"),
#                names_to = "Day",
#                values_to = "normalized_value") %>%
#   mutate("method" = 
#            case_when(feature %in% rna$gene ~ "RNA",
#                      feature %in% rownames(microbiome_genus) ~ "16S",
#                      feature %in% rownames(nmf) ~ "NMF",
#                      feature %in% rownames(cyto) ~ "CYTO")) %>% 
#   select(group, method, cluster, feature) %>%
#   group_by(group, method, cluster) %>%
#   distinct() %>%
#   tally()
# 
# write_rds(df_kmeans_summary, paste0(tab_dir, "df_kmeans_summary.rds"))
# 
# plotKmeans <- function(res_kmeans, summary_df=NULL, y_lim=c(-3,4.2), ncol, feature_table=F){
#   library(ggpmisc)
#   library(dplyr)
#   library(tibble)
#   
#   res <- 
#     res_kmeans %>%
#       mutate("idx" = paste0(group, "_", cluster))
#   
#   gg <-
#     res %>%
#     pivot_longer(starts_with("Day"),
#                  names_to = "Day",
#                  values_to = "normalized_value") %>%
#     ggplot(aes(x=Day, y = normalized_value))+
#     geom_line(alpha = 0.01, linewidth = 0.1, aes(group=feature))+
#     geom_boxplot(width = 0.2, outlier.shape=NA, alpha = 0.9)+
#     facet_wrap(~idx, ncol = ncol, scales = "free_x")+
#     theme(axis.text.x = element_text(angle=55, hjust = 1, vjust = 1))+
#     ylim(y_lim)+
#     geom_vline(xintercept = 3.5, linetype = "dashed")
#   
#   
#   if(!is.null(summary_df)&isTRUE(feature_table)){
#     tb <- 
#       summary_df %>%
#       ungroup() %>%
#       mutate("idx" = paste0(group, "_", cluster)) %>%
#       filter(idx %in% res$idx) %>%
#       select(-group, -cluster)
#     
#     
#     tbs <- lapply(split(tb, tb$idx), "[", -3)
#     
#     df <- tibble(x = rep(-Inf, length(tbs)),
#                  y = rep(Inf, length(tbs)),
#                  idx = levels(as.factor(tb$idx)),
#                  tbl = tbs)
#     
#     #Table theme 
#     myt <- ttheme_minimal(base_size = 10,
#                           core = list(
#                             padding = unit(c(2,2), "mm"),
#                             bg_params=list(fill=c("white"))
#                           ))
#     # myt <- ttheme_default(base_size = 6,
#     #   # Use hjust and x to left justify the text
#     #   # Alternate the row fill colours
#     #   core = list(fg_params=list(hjust = 1, x=1),
#     #               bg_params=list(fill=c("yellow", "pink")),
#     #               padding=unit(c(2,2),"mm")
#     #               ),
#     #   
#     #   # Change column header to white text and red background
#     #   colhead = list(fg_params=list(col="white"),
#     #                  bg_params=list(fill="red"))
#     # )
#    out <- 
#     gg + 
#       geom_table(data = df, aes(x = 1, y = 4.2, label = tbl),
#                  hjust = 0, vjust = 1, table.theme = myt)
#    return(out)
#   } else if(isTRUE(feature_table) & is.null(summary_df)){
#     error("Missing summary df")
#     } else
#   
#   return(gg)
# 
# }
# 
# plt_kmeans_full<- 
# plotKmeans(res_kmeans %>% filter(grepl("full", group)), 
#            df_kmeans_summary, ncol = 2, feature_table = T)+
#   labs(title = "K-means clustering")
# 
# plt_kmeans_flare<- 
#   plotKmeans(res_kmeans %>% filter(grepl("flare", group)) %>% select(-Day_06, -Day_08, -Day_10), 
#              df_kmeans_summary, ncol = 2, feature_table = T)+
#   labs(title = "K-means clustering")
# 
# ggsave(paste0(fig_dir, "00_kmeans_full.png"), plt_kmeans_full, width = 10, height = 10, bg = "white")
# ggsave(paste0(fig_dir, "00_kmeans_flare.png"), plt_kmeans_flare, width = 10, height = 10, bg = "white")
# 
# 
# 
# #-------------------------------------------------------------------------------
# # Plot Centered and Scaled Expression over time for all samples 
# #-------------------------------------------------------------------------------
# 
# df_le_longit_scaled <- 
#   lapply(data_list_le, function(x) {
#     feats <- row.names(x)
#     
#     df <- orderSamplesbyDay(x) %>% t() %>% 
#       scale() %>% t()
#     
#     return(data.frame(df, row.names = feats))
#   })
# 
# names(df_le_longit_scaled) <- names(data_list_le)
# 
# 
# plt_le_longit <- lapply(seq_along(df_le_longit_scaled), function(x){
#   df <- df_le_longit_scaled[[x]]
#   
#   df <- df %>% 
#     pivot_longer(everything(), 
#                  names_to = "sample", 
#                  values_to = "scaled_centered")
#   
#   plt<-
#   ggplot(df, aes(x=sample, y = scaled_centered))+
#     geom_boxplot(width = 0.3, outlier.shape=NA)+
#     theme(axis.text.x = element_blank())+
#     labs(title = names(df_le_longit_scaled)[x])
#   
#   ggsave(paste0(fig_dir, "00_plt_", names(df_le_longit_scaled)[x], 
#                 "_Scaled.png"), plt, width = 14, height = 5, bg = "white")
# })
# 
# 
# #-------------------------------------------------------------------------------
# # Identify Samples with high median scaled expression (for RNA)
# #-------------------------------------------------------------------------------
# 
# df_median_zscore <- lapply(df_le_longit_scaled, function(x){
#   
#   df <- x %>% 
#     pivot_longer(everything(), 
#                  names_to = "sample", 
#                  values_to = "scaled_centered") %>%
#     group_by(sample) %>%
#     summarize("median_scaled_centered" = median(scaled_centered))
#   
#   median_data <- df %>%
#     mutate(z_score_median = (median_scaled_centered - mean(median_scaled_centered)) / sd(median_scaled_centered)) %>%
#     filter(abs(z_score_median)>3) %>% pull(sample)
# 
# }) %>% unlist()
# 
# df_median_zscore
# 
# 
# #-----------------------------------------------------------------------------------
# # Can we do a kruskal wallace test to test for differences in mean between groups?
# #-----------------------------------------------------------------------------------
# 
# head(res_kmeans)
# 
# # Export Data 
# 
# write_csv(data.frame(df_le_fulldays, "gene" = row.names(df_le_fulldays)),
#           paste0(tab_dir, "00_AllFeatures_NormScaled_full.csv"))
# 
# write_csv(res_kmeans, paste0(tab_dir, "00_AllFeatures_KmeansRes_full.csv"))
# 
