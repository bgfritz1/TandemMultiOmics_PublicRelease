## ---------------------------------------
##
## Script name: XX_GenerateFigures.R
##
## Purpose of script: 
## This script will consolidate all of the code to generate figures 
## into a single script. 
##
## Author: Blaine Fritz
##
## Date Created: 2024-09-17
##
## Email: bgfritz@sund.ku.dk
##
## ---------------------------------------
##
## Notes:
##   
##
## Setup -----------------------------------------------------------------------

## Clear workspace -------------------------------------------------------------
rm(list = ls())

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

## Check that output directories exist and, if not, create them ----------------

checkOutputDir()

##------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# TLSS, EASI, POEM
#-------------------------------------------------------------------------------


# TLSS Heatmap ------------------------------------------------------------------

df_tlss_total <- read_delim(paste0(tab_dir, "00_df_tlss_total.csv")) %>%
  column_to_rownames("study_id")

df_tlss_region <- read_delim(paste0(tab_dir, "00_df_tlss_all.csv"))  %>%
  column_to_rownames("study_id") 


plt_hmap_tlss_region<-
  ComplexHeatmap::Heatmap(as.matrix(df_tlss_region), column_title = "TLSS Regions",
                          name = "TLSS Region",
                          cluster_columns = F,
                          row_names_gp = gpar(fontsize = 8),
                          column_names_gp = gpar(fontsize = 8),
                          col = circlize::colorRamp2(c(0,max(df_tlss_region, na.rm=T)),
                                                     c("#440154", "#FDE725")))

plt_hmap_tlss_total<-
  ComplexHeatmap::Heatmap(as.matrix(df_tlss_total), column_title = "TLSS Total",
                          name = "TLSS Total",
                          cluster_columns = F,
                          row_names_gp = gpar(fontsize = 8),
                          column_names_gp = gpar(fontsize = 8),
                          col = circlize::colorRamp2(c(0,max(df_tlss_total, na.rm=T)),
                                                     c("#440154", "#FDE725")))

plt_hmap_tlss_final <- plt_hmap_tlss_region + plt_hmap_tlss_total

pdf(paste0(fig_dir, "plt_hmap_tlss.pdf"), width = 8, height = 5)
draw(plt_hmap_tlss_final )
dev.off()


# EASI Heatmap -----------------------------------------------------------------

df_easi_total <- read_delim(paste0(tab_dir, "00_df_easi_total.csv")) %>%
  column_to_rownames("study_id") 

df_easi_region <- read_delim(paste0(tab_dir, "00_df_easi_region.csv"))  %>%
  column_to_rownames("study_id")

plt_hmap_easi_region<-
  ComplexHeatmap::Heatmap(as.matrix(df_easi_region), column_title = "EASI Regions", 
                          name = "EASI Score",
                          cluster_columns = F,
                          clustering_method_rows = "ward.D2",
                          row_names_gp = gpar(fontsize = 7),
                          column_names_gp = gpar(fontsize = 7),
                          col = circlize::colorRamp2(c(0,max(df_easi_region, na.rm = T)),
                                                     c("#440154", "#FDE725")))

plt_hmap_easi_total<-
  ComplexHeatmap::Heatmap(as.matrix(df_easi_total), column_title = "EASI Total",
                          name = "Total EASI Score",
                          cluster_rows = T,
                          cluster_columns = F,
                          clustering_method_rows = "ward.D2",
                          row_names_gp = gpar(fontsize = 7),
                          column_names_gp = gpar(fontsize = 7),
                          split = 3,
                          col = circlize::colorRamp2(c(0,max(df_easi_total, na.rm = T)),
                                                     c("#440154", "#FDE725")))

plt_hmap_easi_final <- plt_hmap_easi_region + plt_hmap_easi_total

pdf(paste0(fig_dir, "plt_hmap_easi.pdf"), width = 8, height = 5)
draw(plt_hmap_easi_final)
dev.off()


# POEM Heatmap -----------------------------------------------------------------

df_poem <- read_delim(paste0(tab_dir, "00_df_poem.csv")) %>% 
  column_to_rownames("study_id") 

plt_hmap_poem <- 
  ComplexHeatmap::Heatmap(as.matrix(df_poem),
                          name = "POEM Score",
                          cluster_rows = F,
                          cluster_columns = F,
                          clustering_method_rows = "ward.D2",
                          col = circlize::colorRamp2(c(0,max(df_poem, na.rm = T)),
                                                     c("#440154", "#FDE725")))

pdf(paste0(fig_dir, "plt_hmap_poem.pdf"), width = 8, height = 5)
draw(plt_hmap_poem)
dev.off()

# Itch Heatmap -----------------------------------------------------------------

df_itch <- read_delim(paste0(tab_dir, "00_df_itch.csv")) %>% 
  column_to_rownames("study_id") 

plt_hmap_itch <- 
  ComplexHeatmap::Heatmap(as.matrix(df_itch),
                          name = "Itch Score",
                          cluster_rows = F,
                          cluster_columns = F,
                          clustering_method_rows = "ward.D2",
                          col = circlize::colorRamp2(c(0,max(df_itch, na.rm = T)),
                                                     c("#440154", "#FDE725")))

pdf(paste0(fig_dir, "plt_hmap_itch.pdf"), width = 8, height = 5)
draw(plt_hmap_itch)
dev.off()


# TLSS vs Time -----------------------------------------------------------------

plt_tlss_time <- 
  #Format the data a bit
  df_tlss_total %>% 
  rownames_to_column("study_id") %>%
  pivot_longer(
    cols = !study_id,
    names_to = c("var", "day"),
    names_sep = "_total_",
    values_to = "tlss") %>% 
  mutate(day = factor(day, levels = c(1:10))) %>% #Make sure day is in the right order
  #Make the plot 
  ggplot(aes(x = day, y = tlss)) +
  geom_jitter(width = 0.1, size = 1, alpha = 0.7) +
  geom_boxplot(width = 0.5, alpha = 0.5, color = "#3d3d3d", outlier.shape = NA) + 
  #geom_line(aes(group = study_id, color = factor(cluster)), alpha = 0.3, linewidth = 0.8) +
  #geom_line(aes(group = study_id), alpha = 0.1, linewidth = 2)+
  #facet_grid(~cluster) +
  geom_vline(xintercept = 5.5, linetype = "dashed")+
  labs(
    title = "TLSS Distribution by Day",
    x = "Day",
    y = "Total TLSS"#,
    #color = "Cluster"
  )
  #+
  #theme_minimal(base_size = 8) +
  #theme(
  #  plot.title = element_text(hjust = 0.5, size = 8, face = "bold"),
  #  axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
  #  legend.position = c(0.94, 0.95),
  #  legend.background = element_rect(fill = "white", 
  #                                   color = "#3d3d3d", linewidth= 0.1), # Background and border
  #  legend.justification = c("right", "top"),
  #  legend.direction = "horizontal",
  #  legend.box.just = "right",
  #  legend.margin = margin(3, 3, 3, 3),
  #  strip.background = element_blank(),
  #  strip.text.x = element_blank()
  #) 


