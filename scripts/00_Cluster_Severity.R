## ---------------------------------------
##
## Script name: 00_Cluster_Severity.R
##
## Purpose of script: 
## Identify and describe groups of patients with 
## differing AD flare trajectories
##
## Author: Blaine Fritz
##
## Date Created: 2024-07-09
##
## Email: bgfritz@sund.ku.dk
##
## ---------------------------------------
##
## Notes:
##   
##
## 
## Setup -----------------------------------------------------------------------

## Clear workspace -------------------------------------------------------------
rm(list = ls())

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

## Check that output directories exist and, if not, create them ----------------

checkOutputDir()

## 
set.seed(132)

##------------------------------------------------------------------------------

#=================
# Import the data 
#==================

# Import metadata
meta_sample <- read_delim(paste0(tab_dir, "01_metadata_samples.csv"))
meta_inclusion <- read_delim(paste0(tab_dir, "01_meta_inclusion.csv"))

# Extract TLSS, EASI, Itch, POEM data 

tlss_all <- get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "tlss")
tlss_total <- get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "tlss_total")

easi_all <- get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "easi")
easi_regions <- get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "easi_region")
easi_total <- get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "easi_total")

itch <- 
  meta_sample %>%
    filter(skin_type == "LE") %>%
    select(study_id, visit, pos_itch) %>%
    distinct() %>%
    pivot_wider(id_cols = study_id, 
                names_from = visit, 
                names_prefix = "itch_",
                values_from = pos_itch) %>% 
    select(study_id, paste0("itch_0", 1:9), "itch_10") %>% #order the columns
    column_to_rownames("study_id")

poem_dlqi <- 
  meta_sample %>% 
    filter(visit %in% c("01","10") & skin_type == "LE") %>%
    select(study_id, visit, dlqi_score, calc_poem) %>% 
    distinct() %>%
    pivot_wider(id_cols = study_id, 
                names_from = visit,
                values_from = c(dlqi_score, calc_poem)) %>%
    select(-dlqi_score_10)

# Apply Heirarchical clustering to TLSS all 

clust_tlss_all <- hclust(dist(tlss_all, method = "euclidean"), method = "ward.D2")
clusters_tlss_all <- dendextend::cutree(clust_tlss_all, k=3)

clust_easi_region <- hclust(dist(easi_regions, method = "euclidean"), method = "ward.D2")
clusters_easi_region <- dendextend::cutree(clust_easi_region, k=3)

clust_itch <- hclust(dist(itch, method = "euclidean"), method = "ward.D2")
clusters_itch <- dendextend::cutree(clust_itch, k=3)

# Plot Some Heatmaps 
plt_Heatmap_tlss_all<-
ComplexHeatmap::Heatmap(tlss_all, column_title = "TLSS Subcategories", 
                        name = "TLSS Score",
                        split = clusters_tlss_all,
                        cluster_columns = F,
                        clustering_method_rows = "ward.D2",
                        row_names_gp = gpar(fontsize = 10),
                        column_names_gp = gpar(fontsize = 10),
                        col = circlize::colorRamp2(c(0,3),
                                                   c("#440154", "#FDE725")))

plt_Heatmap_tlss_total<-
  ComplexHeatmap::Heatmap(tlss_total, column_title = "TLSS Total",
                          name = "Total TLSS Score",
                          cluster_rows = T,
                          cluster_columns = F,
                          clustering_method_rows = "ward.D2",
                          row_names_gp = gpar(fontsize = 10),
                          column_names_gp = gpar(fontsize = 10),
                          split = 3,
                          col = circlize::colorRamp2(c(0,15),
                                                     c("#440154", "#FDE725")))

plt_Heatmap_easi_region<-
  ComplexHeatmap::Heatmap(easi_regions, column_title = "EASI Regions",
                          name = "EASI (region)",
                          cluster_columns = F,
                          split = clusters_easi_region,
                          col = circlize::colorRamp2(c(0,max(easi_regions, na.rm=T)),
                                                     c("#440154", "#FDE725")))

plt_Heatmap_easi_total<-
  ComplexHeatmap::Heatmap(easi_total, column_title = "EASI Total",
                          name = "EASI (total)",
                          cluster_rows = T,
                          cluster_columns = F,
                          clustering_method_rows = "ward.D2",
                          split = 3,
                          col = circlize::colorRamp2(c(0,max(easi_total, na.rm=T)),
                                                     c("#440154", "#FDE725")))

plt_Heatmap_itch <- 
  ComplexHeatmap::Heatmap(as.matrix(itch), column_title = "Itch",
                          name="Itch Severity",
                          cluster_rows = T,
                          cluster_columns = F,
                          row_names_gp = gpar(fontsize = 10),
                          column_names_gp = gpar(fontsize = 10),
                          split = clusters_itch,
                          col = circlize::colorRamp2(c(0,max(itch, na.rm=T)),
                                                     c("#440154", "#FDE725")))

plt_Heatmap_poem <- 
  ComplexHeatmap::Heatmap(as.matrix(poem_dlqi %>% select(contains("poem"))), column_title = "POEM",
                          name = "POEM Score",
                          cluster_rows = T,
                          cluster_columns = F,
                          clustering_method_rows = "ward.D2",
                          split = 3,
                          col = circlize::colorRamp2(c(0,28),
                                                     c("#440154", "#FDE725")))

plt_Heatmap_dlqi <- 
  ComplexHeatmap::Heatmap(as.matrix(poem_dlqi %>% select(contains("dlqi"))), column_title = "DLQI",
                          name = "DLQI Score",
                          cluster_rows = T,
                          cluster_columns = F,
                          clustering_method_rows = "ward.D2",
                          split = 3,
                          col = circlize::colorRamp2(c(0,30),
                                                     c("#440154", "#FDE725")))


# Annotation 

# Format metadata for annotation 

df_annot <- 
  meta_inclusion %>% filter(study_id %in% row.names(tlss_all)) %>% 
    column_to_rownames("study_id") 

heat_anno <-
HeatmapAnnotation(df = df_annot[row.names(tlss_all),], which = "row", 
                  simple_anno_size = unit(2, "mm"), show_legend = F,
                  annotation_name_gp = gpar(fontsize = 10))
                  


# Save the plots

png(paste0(fig_dir, "Heatmap_TLSS.png"), width = 12, height = 6, units = "in", res = 600)
draw(plt_Heatmap_tlss_all + plt_Heatmap_tlss_total + heat_anno)
dev.off()

png(paste0(fig_dir, "Heatmap_EASI.png"), width = 8, height = 7, units = "in", res = 600)
draw(plt_Heatmap_easi_region + plt_Heatmap_easi_total)
dev.off()

png(paste0(fig_dir, "Heatmap_Itch.png"), width = 6, height = 7, units = "in", res = 600)
draw(plt_Heatmap_itch)
dev.off()

png(paste0(fig_dir, "Heatmap_POEM_DLQI.png"), width = 6, height = 7, units = "in", res = 600)
draw(plt_Heatmap_poem + plt_Heatmap_dlqi)
dev.off()

# Export clustering data 

clust_out <- 
  bind_rows(list("easi_region" = clusters_easi_region,
                 "tlss_all" = clusters_tlss_all,
                 "itch" = clusters_itch), .id = "data_set") %>%
  pivot_longer(!data_set, 
               names_to = "study_id", 
               values_to = "cluster") %>%
  select(study_id, data_set, cluster)

write_csv(clust_out, paste0(tab_dir,"00_cluster_SeverityData.csv"))




