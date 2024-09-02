# Figure XX 

source("scripts/00_Cluster_Severity.R")

# 1A - Heatmap 

plt_Heatmap_tlss_all<-
  ComplexHeatmap::Heatmap(tlss_all, column_title = "TLSS Subcategories", 
                          name = "TLSS Score",
                          #split = clusters_tlss_all,
                          cluster_columns = F,
                          clustering_method_rows = "ward.D2",
                          row_names_gp = gpar(fontsize = 7),
                          column_names_gp = gpar(fontsize = 7),
                          col = circlize::colorRamp2(c(0,3),
                                                     c("#440154", "#FDE725")))

plt_Heatmap_tlss_total<-
  ComplexHeatmap::Heatmap(tlss_total, column_title = "TLSS Total",
                          name = "Total TLSS Score",
                          cluster_rows = T,
                          cluster_columns = F,
                          clustering_method_rows = "ward.D2",
                          row_names_gp = gpar(fontsize = 7),
                          column_names_gp = gpar(fontsize = 7),
                          split = 3,
                          col = circlize::colorRamp2(c(0,15),
                                                     c("#440154", "#FDE725")))

fig1_a <- plt_Heatmap_tlss_all + plt_Heatmap_tlss_total

pdf(paste0(fig_dir, "Fig1_A.pdf"), width = 8, height = 5)
draw(fig1_a)
dev.off()

# 1A - Heatmap EASI

plt_Heatmap_easi_regions<-
  ComplexHeatmap::Heatmap(easi_regions, column_title = "EASI Regions", 
                          name = "EASI Score",
                          #split = clusters_tlss_all,
                          cluster_columns = F,
                          clustering_method_rows = "ward.D2",
                          row_names_gp = gpar(fontsize = 7),
                          column_names_gp = gpar(fontsize = 7),
                          col = circlize::colorRamp2(c(0,12),
                                                     c("#440154", "#FDE725")))

plt_Heatmap_easi_total<-
  ComplexHeatmap::Heatmap(easi_total, column_title = "EASI Total",
                          name = "Total EASI Score",
                          cluster_rows = T,
                          cluster_columns = F,
                          clustering_method_rows = "ward.D2",
                          row_names_gp = gpar(fontsize = 7),
                          column_names_gp = gpar(fontsize = 7),
                          split = 3,
                          col = circlize::colorRamp2(c(0,25),
                                                     c("#440154", "#FDE725")))

fig1_a_easi <- plt_Heatmap_easi_regions + plt_Heatmap_easi_total

pdf(paste0(fig_dir, "Fig1_Aeasi.pdf"), width = 8, height = 5)
draw(fig1_a_easi)
dev.off()

# 1B - TLSS vs Time

study_ids <- row.names(tlss_total)

df_fig1_tlss <- 
  tlss_total %>% as.data.frame() %>% 
  mutate(study_id = study_ids) %>%
  pivot_longer(
    cols = !study_id,
    names_to = c("var", "day"),
    names_sep = "_total_",
    values_to = "tlss") %>%
  mutate(day = factor(day, levels = c(1:10))) %>%
  left_join(clust_out %>% 
              filter(data_set == "tlss_all"), by = "study_id") 

fig1_b <- 
  ggplot(df_fig1_tlss, aes(x = day, y = tlss)) +
  geom_jitter(width = 0.1, size = 1, alpha = 0.7) +
  geom_boxplot(width = 0.5, alpha = 0.5, color = "#3d3d3d", outlier.shape = NA) + 
  #geom_line(aes(group = study_id, color = factor(cluster)), alpha = 0.3, linewidth = 0.8) +
  #geom_line(aes(group = study_id), alpha = 0.1, linewidth = 2)+
  #facet_grid(~cluster) +
  geom_vline(xintercept = 5.5, linetype = "dashed")+
  labs(
    title = "TLSS Distribution by Day",
    x = "Day",
    y = "TLSS"#,
    #color = "Cluster"
  ) +
 # scale_color_manual(values = TLSS_clust_cols)+
  theme_minimal(base_size = 8) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 8, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = c(0.94, 0.95),
    legend.background = element_rect(fill = "white", 
                                     color = "#3d3d3d", linewidth= 0.1), # Background and border
    legend.justification = c("right", "top"),
    legend.direction = "horizontal",
    legend.box.just = "right",
    legend.margin = margin(3, 3, 3, 3),
    strip.background = element_blank(),
    strip.text.x = element_blank()
  ) 

pdf(paste0(fig_dir, "Fig1_B.pdf"), width = 3.1, height = 3)
fig1_b
dev.off()


#1C - Change in TLSS by cluster for flare and treat 
fig1_c <- 
df_fig1_tlss %>%
  filter(day %in% c(1,5,10)) %>% 
  pivot_wider( 
    names_from = day,
    names_prefix = "day_", 
    values_from = "tlss") %>% 
    mutate(flare = day_5-day_1,
           treat = day_5-day_10) %>%
  pivot_longer(
    cols = c(flare, treat),
    names_to = "period",
    values_to = "delta_tlss"
  ) %>% mutate(cluster = factor(cluster))%>%
  ggplot(aes(x = period, y = delta_tlss))+
    geom_boxplot(width = 0.5, outlier.shape = NA, color = "gray") + 
    geom_jitter(aes(color = cluster), width = 0.2, size = 1, alpha = 0.7) +
    facet_grid(~cluster) +
  scale_color_manual(values = TLSS_clust_cols)+
  theme_minimal(base_size = 8) +
  theme(legend.position = c(0.5, 0.95),
        legend.background = element_rect(color = "#3d3d3d", linewidth = 0.1),
        legend.direction = "horizontal",
        legend.margin = margin(1, 1, 1, 1),
        strip.background = element_blank(),
        strip.text.x = element_blank()
  )+
  ylim(0,15)+
  labs(y = "\u0394TLSS", x = "Study Period",
       title = "Change in TLSS by Study Period")+
  guides(color = guide_legend("Cluster"))

cairo_pdf(paste0(fig_dir, "Fig1_C.pdf"), width = 2.5, height = 2.5) #Cairo bc of delta symbol
fig1_c
dev.off()
  
#1D - Clusters start differently but end in same place

fig1_d <- 
  df_fig1_tlss %>%
  filter(day %in% c(1, 5, 10)) %>% 
  group_by(cluster, day) %>% 
  mutate(cluster = factor(cluster)) %>%
  ggplot(aes(x = factor(day), y = tlss, fill = cluster)) +
  geom_boxplot(aes(color = cluster), outlier.shape = NA) +  
  geom_point(aes(color = cluster), position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75)) +
  scale_y_continuous(limits = c(0, 15), breaks = seq(0, 15, by = 1)) +
  scale_x_discrete(labels = c("Day 1", "Day 5", "Day 10")) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(
    title = "TLSS Score Over Different Days by Cluster",
    x = "Day",
    y = "TLSS Levels",
    fill = "Cluster",
    color = "Cluster"
  ) 

pdf(paste0(fig_dir, "Fig1_D.pdf"), width = 2.8, height = 2.8)
fig1_d
dev.off()

#1E - Itch 

plt_Heatmap_itch <- 
  ComplexHeatmap::Heatmap(as.matrix(itch), column_title = "Itch",
                          name="Itch Severity",
                          cluster_rows = T,
                          cluster_columns = F,
                          row_names_gp = gpar(fontsize = 6),
                          column_names_gp = gpar(fontsize = 5),
                          #split = clusters_itch,
                          col = circlize::colorRamp2(c(0,max(itch, na.rm=T)),
                                                     c("#440154", "#FDE725")),
                          heatmap_legend_param = list(
                            position = "right",
                            direction = "vertical",
                            title_position = "topcenter",
                            height = 1,
                            title = "Itch\nSeverity",
                            labels_gp = gpar(fontsize = 7),
                            title_gp = gpar(fontsize = 7, fontface = "bold")
                          ))


fig1_e <- plt_Heatmap_itch

pdf(paste0(fig_dir, "Fig1_E.pdf"), width = 3.5, height = 3.5)
#draw(fig1_e + plt_Heatmap_itch_legend, heatmap_legend_side = "right")
draw(fig1_e)
dev.off()

#1F - POEM 


plt_Heatmap_poem <- 
  ComplexHeatmap::Heatmap(as.matrix(poem_dlqi %>% select(contains("poem"))), column_title = "POEM",
                          name = "POEM Score",
                          cluster_rows = T,
                          cluster_columns = F,
                          clustering_method_rows = "ward.D2",
                          row_names_gp = gpar(fontsize = 8),
                          column_names_gp = gpar(fontsize = 8),
                          #split = 3,
                          col = circlize::colorRamp2(c(0,28),
                                                     c("#440154", "#FDE725")))

fig1_f <- draw(plt_Heatmap_poem)

pdf(paste0(fig_dir, "Fig1_F.pdf"), width = 3, height = 3.5)
draw(fig1_f)
dev.off()



