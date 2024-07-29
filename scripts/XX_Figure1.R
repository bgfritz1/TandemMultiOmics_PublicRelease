# Figure XX 

source("scripts/00_Cluster_Severity.R")

# 1A - Heatmap 

plt_Heatmap_tlss_all<-
  ComplexHeatmap::Heatmap(tlss_all, column_title = "TLSS Subcategories", 
                          name = "TLSS Score",
                          split = clusters_tlss_all,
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

# 1B - TLSS vs time by Cluster 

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
  geom_jitter(aes(color = factor(cluster)), width = 0.2, size = 1, alpha = 0.7) +
  #geom_boxplot(width = 0.5, color = "#3d3d3d") + 
  geom_line(aes(group = study_id, color = factor(cluster)), alpha = 0.3, linewidth = 0.8) +
  facet_grid(~cluster) +
  labs(
    title = "TLSS Distribution Over Days by Cluster",
    x = "Day",
    y = "TLSS",
    color = "Cluster"
  ) +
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
  ) +
  scale_color_brewer(palette = "Set1")

pdf(paste0(fig_dir, "Fig1_B.pdf"), width = 4.1, height = 2.5)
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
  ) %>% 
  ggplot(aes(x = period, y = delta_tlss))+
    geom_boxplot(width = 0.5, outlier.shape = NA, color = "gray") + 
    geom_jitter(aes(color = factor(cluster)), width = 0.2, size = 1, alpha = 0.7) +
    facet_grid(~cluster) +
  scale_fill_brewer(palette = "Dark2") +
  theme_minimal(base_size = 8) +
  ylim(0,15)+
  labs(y = "\u0394TLSS")

cairo_pdf(paste0(fig_dir, "Fig1_C.pdf"), width = 2.8, height = 2.8) #Cairo bc of delta symbol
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

fig1_e <- plt_Heatmap_itch

pdf(paste0(fig_dir, "Fig1_E.pdf"), width = 4.4, height = 3.5)
draw(fig1_e)
dev.off()

#1F - POEM 

fig1_f <- draw(plt_Heatmap_poem)

pdf(paste0(fig_dir, "Fig1_F.pdf"), width = 3, height = 3.5)
draw(fig1_f)
dev.off()



