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

cyto <- read_delim(paste0(tab_dir, "01_cyto_preproc.csv")) %>%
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

# Different study periods 
all_days <- c("Day_01","Day_03","Day_05","Day_06","Day_08","Day_10")
flare_days <- c("Day_01","Day_03","Day_05")
treat_days <- c("Day_06","Day_08","Day_10")


# Filter Days and Scale

#Lesional 
df_le_fulldays <- FilterandScale(data_list_le_day, days = all_days)
df_le_flaredays <- FilterandScale(data_list_le_day, days = flare_days)
df_le_treatdays <- FilterandScale(data_list_le_day, days = treat_days)

#Non-lesional 

df_nl_fulldays <- FilterandScale(data_list_nl_day, days = all_days)
df_nl_flaredays <- FilterandScale(data_list_nl_day, days = flare_days)
df_nl_treatdays <- FilterandScale(data_list_nl_day, days = treat_days)

#-------------------------------------------------------------------------------
# Cluster longitudinal features 
#-------------------------------------------------------------------------------


res_kmeans <- list(
  "le_fulldays" = runFeatureKmeans(df_le_fulldays, n_clust=2, seed = project_seed),
  "le_flaredays"= runFeatureKmeans(df_le_flaredays, n_clust=2, seed = project_seed),
  "nl_fulldays" =  runFeatureKmeans(df_nl_fulldays, n_clust=2, seed = project_seed),
  "nl_flaredays" =  runFeatureKmeans(df_nl_flaredays, n_clust=2, seed = project_seed)
) %>% bind_rows(.id = "group") 

# Summarize how many features from each group are in each cluster

df_kmeans_summary <-
  res_kmeans %>%
  pivot_longer(starts_with("Day"),
               names_to = "Day",
               values_to = "normalized_value") %>%
  mutate("method" = 
           case_when(feature %in% rna$gene ~ "RNA",
                     feature %in% rownames(microbiome_genus) ~ "16S",
                     feature %in% rownames(nmf) ~ "NMF",
                     feature %in% rownames(cyto) ~ "CYTO")) %>% 
  select(group, method, cluster, feature) %>%
  group_by(group, method, cluster) %>%
  distinct() %>%
  tally()

write_rds(df_kmeans_summary, paste0(tab_dir, "df_kmeans_summary.rds"))

plotKmeans <- function(res_kmeans, summary_df=NULL, y_lim=c(-3,4.2), ncol, feature_table=F){
  library(ggpmisc)
  library(dplyr)
  library(tibble)
  
  res <- 
    res_kmeans %>%
      mutate("idx" = paste0(group, "_", cluster))
  
  gg <-
    res %>%
    pivot_longer(starts_with("Day"),
                 names_to = "Day",
                 values_to = "normalized_value") %>%
    ggplot(aes(x=Day, y = normalized_value))+
    geom_line(alpha = 0.01, linewidth = 0.1, aes(group=feature))+
    geom_boxplot(width = 0.2, outlier.shape=NA, alpha = 0.9)+
    facet_wrap(~idx, ncol = ncol, scales = "free_x")+
    theme(axis.text.x = element_text(angle=55, hjust = 1, vjust = 1))+
    ylim(y_lim)+
    geom_vline(xintercept = 3.5, linetype = "dashed")
  
  
  if(!is.null(summary_df)&isTRUE(feature_table)){
    tb <- 
      summary_df %>%
      ungroup() %>%
      mutate("idx" = paste0(group, "_", cluster)) %>%
      filter(idx %in% res$idx) %>%
      select(-group, -cluster)
    
    
    tbs <- lapply(split(tb, tb$idx), "[", -3)
    
    df <- tibble(x = rep(-Inf, length(tbs)),
                 y = rep(Inf, length(tbs)),
                 idx = levels(as.factor(tb$idx)),
                 tbl = tbs)
    
    #Table theme 
    myt <- ttheme_minimal(base_size = 10,
                          core = list(
                            padding = unit(c(2,2), "mm"),
                            bg_params=list(fill=c("white"))
                          ))
    # myt <- ttheme_default(base_size = 6,
    #   # Use hjust and x to left justify the text
    #   # Alternate the row fill colours
    #   core = list(fg_params=list(hjust = 1, x=1),
    #               bg_params=list(fill=c("yellow", "pink")),
    #               padding=unit(c(2,2),"mm")
    #               ),
    #   
    #   # Change column header to white text and red background
    #   colhead = list(fg_params=list(col="white"),
    #                  bg_params=list(fill="red"))
    # )
   out <- 
    gg + 
      geom_table(data = df, aes(x = 1, y = 4.2, label = tbl),
                 hjust = 0, vjust = 1, table.theme = myt)
   return(out)
  } else if(isTRUE(feature_table) & is.null(summary_df)){
    error("Missing summary df")
    } else
  
  return(gg)

}

plt_kmeans_full<- 
plotKmeans(res_kmeans %>% filter(grepl("full", group)), 
           df_kmeans_summary, ncol = 2, feature_table = T)+
  labs(title = "K-means clustering")

plt_kmeans_flare<- 
  plotKmeans(res_kmeans %>% filter(grepl("flare", group)) %>% select(-Day_06, -Day_08, -Day_10), 
             df_kmeans_summary, ncol = 2, feature_table = T)+
  labs(title = "K-means clustering")

ggsave(paste0(fig_dir, "00_kmeans_full.png"), plt_kmeans_full, width = 10, height = 10, bg = "white")
ggsave(paste0(fig_dir, "00_kmeans_flare.png"), plt_kmeans_flare, width = 10, height = 10, bg = "white")



#-------------------------------------------------------------------------------
# Plot Centered and Scaled Expression over time for all samples 
#-------------------------------------------------------------------------------

df_le_longit_scaled <- 
  lapply(data_list_le, function(x) {
    feats <- row.names(x)
    
    df <- orderSamplesbyDay(x) %>% t() %>% 
      scale() %>% t()
    
    return(data.frame(df, row.names = feats))
  })

names(df_le_longit_scaled) <- names(data_list_le)


plt_le_longit <- lapply(seq_along(df_le_longit_scaled), function(x){
  df <- df_le_longit_scaled[[x]]
  
  df <- df %>% 
    pivot_longer(everything(), 
                 names_to = "sample", 
                 values_to = "scaled_centered")
  
  plt<-
  ggplot(df, aes(x=sample, y = scaled_centered))+
    geom_boxplot(width = 0.3, outlier.shape=NA)+
    theme(axis.text.x = element_blank())+
    labs(title = names(df_le_longit_scaled)[x])
  
  ggsave(paste0(fig_dir, "00_plt_", names(df_le_longit_scaled)[x], 
                "_Scaled.png"), plt, width = 14, height = 5, bg = "white")
})


#-------------------------------------------------------------------------------
# Identify Samples with high median scaled expression (for RNA)
#-------------------------------------------------------------------------------

df_median_zscore <- lapply(df_le_longit_scaled, function(x){
  
  df <- x %>% 
    pivot_longer(everything(), 
                 names_to = "sample", 
                 values_to = "scaled_centered") %>%
    group_by(sample) %>%
    summarize("median_scaled_centered" = median(scaled_centered))
  
  median_data <- df %>%
    mutate(z_score_median = (median_scaled_centered - mean(median_scaled_centered)) / sd(median_scaled_centered)) %>%
    filter(abs(z_score_median)>3) %>% pull(sample)

}) %>% unlist()

df_median_zscore


#-----------------------------------------------------------------------------------
# Can we do a kruskal wallace test to test for differences in mean between groups?
#-----------------------------------------------------------------------------------

head(res_kmeans)

# Export Data 

write_csv(data.frame(df_le_fulldays, "gene" = row.names(df_le_fulldays)),
          paste0(tab_dir, "00_AllFeatures_NormScaled_full.csv"))

write_csv(res_kmeans, paste0(tab_dir, "00_AllFeatures_KmeansRes_full.csv"))

