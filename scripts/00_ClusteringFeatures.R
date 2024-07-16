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
le_clust_flarefeats <- cutree(hclust_le_full_flarefeats, k = 6)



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

write_csv(clust_features_out, paste0(tab_dir, "clust_features.csv"))

#-------------------------------------------------------------------------------

#Summary Plot 

# plt_feature_clusters<-
#  data.frame(data_comb_le_de) %>% 
#   rownames_to_column("feature") %>%
#   left_join(df_clusters, by = "feature") %>%
#   pivot_longer(c(-cluster, -feature), names_to = "Day", values_to = "norm_val") %>% 
#   ggplot(aes(x=Day, y = norm_val, group = feature, color = factor(cluster))) +
#   geom_line(alpha = 0.3)+
#   facet_grid(~cluster)+
#   theme(axis.text.x = element_text(angle = 90))
# 
# plt_feature_clusters



# Plot features per cluster

# data_comb_le_de %>% 
# rownames_to_column("feature") %>%
#   left_join(df_clusters, by = "feature") %>%
#   left_join(sig_features, by = "feature") %>% 
#   pivot_longer(starts_with("Day"), names_to = "Day", values_to = "norm_val") %>% 
#   group_by(cluster) %>% 
#   mutate("total_features" = length(unique(feature))) %>%
#   group_by(cluster, group) %>%
#   mutate(n = length(unique(feature))) %>% 
#   select(cluster, group, n, total_features) %>% 
#   distinct() %>%
#   mutate("rel_abund" = n/total_features*100) %>%
#   ggplot(aes(x=cluster, y = rel_abund, fill = group),
#          axis.text.x = element_text(angle = 45, hjust = 1))
#   geom_bar(stat="identity")+
#   theme(axis.text.x = element_text(angle = 90))
#   labs(y = "Normalized Value",
#        x = "Study Day")
# 
# 
# 
# 
# ggsave(paste0(fig_dir, "00_plt_dendo.png"), p2, height = 8, width = 15, bg = "white")
# ggsave(paste0(fig_dir, "00_plt_dendexpr.png"),plt_feature_clusters, height = 8, width = 12, bg = "white")
# 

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
