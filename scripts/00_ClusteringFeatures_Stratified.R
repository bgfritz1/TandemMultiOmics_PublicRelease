## ---------------------------------------
##
## Script name: 00_ClusteringFeatures.R
##
## Purpose of script: 
## Identify clusters of features which demonstrate similar longitudinal 
## patterns
## 
## 
##
## Author: Blaine Fritz
##
## Date Created: 2024-07-23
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
## Import the Main Data --------------------------------------------------------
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

#Import significant features

sig_features <- list(
  "rna" = read_delim(paste0(tab_dir, "00_SigFeatures_rna.csv")),
  "micro" = read_delim(paste0(tab_dir, "00_SigFeatures_micro.csv")),
  "lipid" = read_delim(paste0(tab_dir, "00_SigFeatures_lipid.csv"))%>%
    rename(padj = adj.P.Val),
  "nmf" = read_delim(paste0(tab_dir, "00_SigFeatures_nmf.csv")),
  "cyto" = read_delim(paste0(tab_dir, "00_SigFeatures_cyto.csv"))
)

#Format for consistency
sig_features <- lapply(sig_features, function(x) x[,c("feature", "visit", "padj")])

## -----------------------------------------------------------------------------
## Select Features - Flare and Time-dependent
## -----------------------------------------------------------------------------

visit_flare <- c("01","02","03","04","05")
visit_treat <- c("06","07","08","09","10")

selected_features <- 
  bind_rows(sig_features, .id = "data_type") %>% 
  filter(visit %in% c("01","02", "03","04","05")) %>% 
  group_by(feature) %>%
  tally() %>% 
  filter(n<5) %>%
  pull(feature) #Assume features DE at all LE timepoints don't change


## -----------------------------------------------------------------------------
## Normalize the data
## -----------------------------------------------------------------------------

data_list <- list(
  "rna" = NormalizeData(rna, data_type = "rna"),
  "micro" = NormalizeData(microbiome, data_type = "microbiome"),
  "lipid" = log2(lipid+1),
  "nmf" = log2(nmf+1), 
  "cyto" = log2(cyto+1))


data_list_le <- lapply(data_list, function(x) x[,grepl("TM_[0-9]{2}_[0-1][0,1,3,5,6,8]_.*_LE", colnames(x))])


hclust_le_full_flarefeats <-   run_hclust(data_list = data_list_le, 
                                          features = selected_features)


plt_dend_le_full_flarefeats <- PlotDendogram(hclust_le_full_flarefeats)


le_clust_flarefeats <- cutree(hclust_le_full_flarefeats, k = 5)



plt_le_flaregenes_clust_expression <- 
  lapply(data_list_le, calculate_daily_means) %>%
  bind_rows() %>% t() %>% scale() %>% t() %>% as.data.frame() %>%
  rownames_to_column("feature") %>%
  filter(feature %in% selected_features) %>% 
  left_join(data.frame("feature" = names(le_clust_flarefeats), "cluster" = le_clust_flarefeats),
            by = "feature") %>% 
  mutate(cluster = paste0("Cluster ", cluster)) %>%
  pivot_longer(c(-cluster, -feature), names_to = "Day", values_to = "norm_val") %>%
  mutate(Day = gsub("Day_", " ", Day)) %>%
  ggplot(aes(x = Day, y = norm_val, group = feature, color = factor(cluster))) +
  geom_line(alpha = 0.1, linewidth = 0.7) +  # Adjust line transparency and size
  geom_vline(xintercept = 3.5, linetype = "dashed")+
  geom_smooth(aes(group = cluster), method = "loess", se = FALSE, size = 1) +
  facet_wrap(~cluster, ncol = 5) +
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