## ---------------------------------------
##
## Script name: 01_Clustering.R
##
## Purpose of script: 
## 
##
## Author: Blaine Fritz
##
## Date Created: 
##
## Email: bgfritz@sund.ku.dk
##
##  ----------------------------------------------------------------------------
##
## Notes:
##   
##
##  ----------------------------------------------------------------------------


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
  filter(!if_any(everything(), is.na))

meta_samples <- read_delim(paste0(tab_dir, "01_meta_samples.csv"))

df_codinggenes <- read_delim(paste0(here::here(),"/data/20240214_CodingGenes.csv"))


#-------------------------------------------------------------------------------
# Normalize and Subset data 
#-------------------------------------------------------------------------------

# For all data, try to keep samples as columns and features as rows 

# Normalize Data 

rna_norm <- calcNorm(rna, data_type = "rna")
microbiome_norm <- calcNorm(microbiome, data_type = "16S")
cyto_norm <- calcNorm(cyto, data_type = "cyto")
nmf_norm <- calcNorm(nmf, data_type = "nmf")

# Only look at the Top X features with highest variance (for datasets with many features)

rna_norm_highVar <- getHighVarFeat(rna_norm, margin=1, n_top = 500)
microbes_highvar <- row.names(getHighVarFeat(microbiome_norm, margin=1, n_top = 500))

#Only look at protein-coding genes 
rna_norm_coding <- rna_norm[row.names(rna_norm) %in% df_codinggenes$ensembl_gene_id,]

# Calculate Distances - Sample-Sample  

rna_dist <- calcDistances(rna_norm, data_type = "rna")
microbiome_dist <- calcDistances(microbiome, data_type = "16S") 
nmf_dist <- calcDistances(nmf_norm, data_type = "nmf")
cyto_dist <- calcDistances(cyto_norm, data_type = "cyto")


rna_dist_highVar <- calcDistances(rna_norm_highVar, data_type = "rna")
rna_dist_coding <- calcDistances(rna_norm_coding, data_type = "rna")
microbe_dist_highVar <-  calcDistances(microbiome[,microbes_highvar], data_type = "16S")


#==========================
# Clustering
#==========================

# n_clust = 3 
# 
# getClust <-function(data, n_clust, on_PCA = F){
#   if(on_PCA){
#     df <- prcomp(data)
#     kmeans <- kmeans(df$rotation[,c("PC1","PC2")],
#                      centers = n_clust)
#     return(kmeans)
#   } else {
#     km <- kmeans(data, centers = n_clust)
#     return(km)
#   }
# }
# 
# test <- getClust(rna_filter, n_clust = 3, on_PCA = T)


##==========================
# PCA 
#==========================

#For PCA, variables are expected to be in the rows and samples in the column

vars <- c("skin_type", "visit", "total_tlss")

pca_microbiome <- makePCAvars(microbiome_norm, vars, lab_out = F)
pca_nmf <- makePCAvars(nmf_norm, vars, lab_out = F)
pca_rna <- makePCAvars(rna_norm, vars, lab_out = F)
pca_cyto <- makePCAvars(cyto_norm, vars, lab_out= F)
pca_rna_highvar <- makePCAvars(rna_norm_highVar, vars, lab_out= F)
pca_rna_coding <- makePCAvars(rna_norm_coding, vars, lab_out= F)

#==========================
# Sample Distance Heatmaps
#==========================

set.seed(100)

# RNA - All Genes 

heat_rna_dist <- makeHeatmap(rna_dist, 
                             getMetadata(colnames(rna_dist)), 
                             name = "Bray-Curtis",
                             main = "Pairwise Distance: RNA-seq\n(All Genes)")

png(paste0(fig_dir, "00_heatmap_PairWiseDistance_rna.png"), height = 10, width = 10, units = "in", res = 300)
draw(heat_rna_dist)
dev.off()

# RNA - Protein Coding

heat_rna_dist_coding <- makeHeatmap(rna_dist_coding, 
                             getMetadata(colnames(rna_dist_coding)), 
                             name = "Bray-Curtis",
                             main = "Pairwise Distance: RNA-seq\n(Protein-Coding Genes)")

png(paste0(fig_dir, "00_heatmap_PairWiseDistance_rnaCoding.png"), height = 10, width = 10, units = "in", res = 300)
draw(heat_rna_dist_coding)
dev.off()

# RNA - HighVar

heat_rna_dist_highvar <- makeHeatmap(rna_dist_highVar, 
                             getMetadata(colnames(rna_dist_highVar)), 
                             name = "Bray-Curtis",
                             main = "Pairwise Distance: RNA-seq\n(High Variance Genes - Top 200)")

png(paste0(fig_dir, "00_heatmap_PairWiseDistance_rnaHighVar.png"), height = 10, width = 10, units = "in", res = 300)
draw(heat_rna_dist_highvar)
dev.off()


# Microbiome 

heat_micro_dist <- makeHeatmap(microbiome_dist, 
                               getMetadata(colnames(microbiome_dist)),
                               name = "Aitchison\nDistance",
                               main = "Pairwise Distance: Microbiome(16S)")

png(paste0(fig_dir, "00_heatmap_PairWiseDistance_micro.png"), height = 10, width = 10, units = "in", res = 300)
draw(heat_micro_dist)
dev.off()

#Microbiome - HighVar 

heat_micro_dist_highVar <- makeHeatmap(microbe_dist_highVar, 
                               getMetadata(colnames(microbe_dist_highVar)),
                               name = "Aitchison\nDistance",
                               main = "Pairwise Distance: Microbiome(16S)")

png(paste0(fig_dir, "00_heatmap_PairWiseDistance_microHighVar.png"), height = 10, width = 10, units = "in", res = 300)
draw(heat_micro_dist_highVar)
dev.off()


# NMF

heat_nmf_dist <- makeHeatmap(nmf_dist, 
                             getMetadata(colnames(nmf_dist)),
                             name = "Euclidean\nDistance",
                             main = "Pairwise Distance: NMF")

png(paste0(fig_dir, "00_heatmap_PairWiseDistance_nmf.png"), height = 10, width = 10, units = "in", res = 300)
draw(heat_nmf_dist)
dev.off()

#Cyto

heat_cyto_dist <- makeHeatmap(cyto_dist, 
                              getMetadata(colnames(cyto_dist)),
                              name = "Euclidean\nDistance",
                              main = "Pairwise Distance: Cytokine")

png(paste0(fig_dir, "00_heatmap_PairWiseDistance_cyto.png"), height = 10, width = 10, units = "in", res = 300)
draw(heat_cyto_dist)
dev.off()


#=================
# Feature Heatmaps 
#=================

heat_rna_highVar_feat <- makeHeatmap(rna_norm_highVar,
                            getMetadata(colnames(rna_norm_highVar)),
                            name = "VST-Normalized Count",
                            main = "RNA-seq - High Variance")

png(paste0(fig_dir, "00_heatmap_rna_norm_highVar.png"), height = 10, width = 10, units = "in", res = 300)
draw(heat_rna_highVar_feat)
dev.off()

heat_rna_coding_feat <- makeHeatmap(rna_norm_coding,
                                    getMetadata(colnames(rna_norm_coding)),
                                    name = "VST-Normalized Count",
                                    main = "RNA-seq - Coding")

png(paste0(fig_dir, "00_heatmap_rna_normcoding.png"), height = 10, width = 10, units = "in", res = 300)
draw(heat_rna_coding_feat )
dev.off()

heat_cyto_feat <- makeHeatmap(cyto_norm,
                                   getMetadata(colnames(cyto_norm)),
                                   name = "Cytokine Level",
                                   main = "Cytokines")

png(paste0(fig_dir, "00_heatmap_cyto.png"), height = 10, width = 10, units = "in", res = 300)
draw(heat_cyto_feat)
dev.off()



#=================
# Format Plots 
#=================

# Move this to a new script eventually??

pcaHeatmap_cyto <- makePCAHeatmaps(pca_cyto, heat_cyto_dist, name = "plt_cyto")
pcaHeatmap_micro <-  makePCAHeatmaps(pca_microbiome, heat_micro_dist, name ="plt_micro")
pcaHeatmap_nmf <- makePCAHeatmaps(pca_nmf, heat_nmf_dist, name ="plt_nmf")
pcaHeatmap_rna <- makePCAHeatmaps(pca_rna, heat_rna_dist, name ="plt_rna")
pcaHeatmap_rnaHighVar <- makePCAHeatmaps(pca_rna_highvar, heat_rna_dist_highvar, name = "plt_rnaHighVar")
pcaHeatmap_rnaCoding <- makePCAHeatmaps(pca_rna_coding, heat_rna_dist_coding, name = "plt_rnaCoding")

# Export Plots - PNG
ggsave(filename = paste0(fig_dir, "00_pcaHeatmap_cyto.png"), pcaHeatmap_cyto, width = 8, height = 12, units = "in")
ggsave(filename = paste0(fig_dir, "00_pcaHeatmap_micro.png"), pcaHeatmap_micro, width = 8, height = 12, units = "in")
ggsave(filename = paste0(fig_dir, "00_pcaHeatmap_nmf.png"), pcaHeatmap_nmf, width = 8, height = 12, units = "in")
ggsave(filename = paste0(fig_dir, "00_pcaHeatmap_rna.png"), pcaHeatmap_rna, width = 8, height = 12, units = "in")
ggsave(filename = paste0(fig_dir, "00_pcaHeatmap_rnaHighVar.png"), pcaHeatmap_rnaHighVar, width = 8, height = 12, units = "in")
ggsave(filename = paste0(fig_dir, "00_pcaHeatmap_rnaCoding.png"), pcaHeatmap_rnaCoding, width = 8, height = 12, units = "in")

# Three Heatmaps 

plt_heatRNA <- as_ggplot(grid.grabExpr(ComplexHeatmap::draw(heat_rna_dist), wrap = TRUE, warn = FALSE))
plt_heatRNA_highvar <- as_ggplot(grid.grabExpr(ComplexHeatmap::draw(heat_rna_dist_highvar), wrap = TRUE, warn = FALSE))
plt_heatRNA_coding <- as_ggplot(grid.grabExpr(ComplexHeatmap::draw(heat_rna_dist_coding), wrap = TRUE, warn = FALSE))


