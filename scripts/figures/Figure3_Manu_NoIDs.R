#======================================================================
# FIGURE 3: Multi-modal inflammation
#======================================================================
source(paste0(here::here(), "/scripts/00_config.R"))


# Figure 3A - DE genes by direction --------------------------------------

deseq_summary <- read_delim(file.path(tab_dir, "rna_seq", "DESeq_summary.csv")) #output by analyzeRNAseq function in RNAseq_Analysis.R
gene_ids <- read_delim("data/20240522_AllGenes.csv")

# Create up/down breakdown
de_updown <- deseq_summary %>%
  tidyr::pivot_longer(
    cols = c(n_up, n_down),
    names_to = "direction",
    values_to = "count"
  ) %>%
  mutate(direction = ifelse(direction == "n_up", "Upregulated", "Downregulated"))

fig_de_updown <- ggplot(de_updown, aes(x = comparison, y = count, fill = direction)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = count), position = position_dodge(width = 0.9), vjust = -0.5, size = 3) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        plot.title = element_text(size = 14, hjust = 0.5)) +
  labs(title = "Differentially Expressed Genes \nby Direction", 
       x = NULL, 
       y = "Number of DE Genes",
       fill = "Direction") +
  scale_fill_manual(values = c("Upregulated" = "#d01816", "Downregulated" = "#13c0be"))


# Figure 3B - Longituindal RNA-seq heatmap  --------------------------------------------------------

# Import the data
rna_de_all <- read_delim(file.path(tab_dir, "rna_seq", "DESeq_LEvsNL_all.csv"))
df_longit_groups <- read_delim(file.path(tab_dir, "rna_seq", "df_longit_features.csv"))

df_rna <- rna_de_all %>% 
    left_join(df_longit_groups, by = "feature") %>% 
    mutate(
      flare_group = factor(flare_group, 
        levels = c(
          "Flare_PersistentEarly_Up",
          "Flare_PersistentEarly_Down",
          "Flare_PersistentMid_Up",
          "Flare_PersistentMid_Down",
          "Flare_PersistentLate_Up",
          "Flare_PersistentLate_Down",
          "Flare_TransientEarly_Up",
          "Flare_TransientEarly_Down",
          "Flare_TransientMid_Up",
          "Flare_TransientMid_Down",
          "Flare_TransientLate_Up",
          "Flare_TransientLate_Down",
          "Flare_Other"
        )
      )
    ) %>% 
  left_join(gene_ids, by = c("feature" = "ensembl_gene_id")) %>% 
  select(external_gene_name, visit, flare_group, log2FoldChange) %>% 
  drop_na() %>% 
  pivot_wider(values_from = log2FoldChange, names_from = visit) %>% 
  group_by(flare_group, external_gene_name) %>%
  mutate(
    mean_flare_l2fc = mean(c(Visit_01, Visit_03, Visit_05))
  ) %>% 
  ungroup()

# Set total number of genes to select
total_genes <- 120

# Calculate proportional allocation with floor, and track remainders using unique genes
group_counts <- df_rna %>%
  group_by(flare_group) %>%
  summarise(n = n_distinct(external_gene_name)) %>%
  mutate(
    prop = n / sum(n) * total_genes,
    n_select = floor(prop),
    remainder = prop - n_select
  )

# For each group, select top unique genes by mean_flare_l2fc
top_genes <- purrr::map_dfr(
  seq_len(nrow(group_counts)),
  function(i) {
    group <- group_counts$flare_group[i]
    n_select <- group_counts$n_select[i]
    print(paste0("selecting ", n_select, " genes from ", group))
    df_rna %>%
      filter(flare_group == group) %>%
      arrange(desc(mean_flare_l2fc)) %>%
      slice_head(n = n_select)
  }
) 

# Filter out flare_groups with less than 7 genes and 'Flare_Other'
valid_groups <- top_genes %>%
  group_by(flare_group) %>%
  filter(n() >= 7) %>%
  pull(flare_group) %>%
  unique()
top_genes <- top_genes %>% 
  filter(flare_group %in% valid_groups) %>%
  filter(flare_group != "Flare_Other")

# Prepare matrix for heatmap: genes as rows, visits as columns
hm_mat <- top_genes %>%
  select(external_gene_name, flare_group, contains("Visit")) %>%
  distinct() %>%
  tibble::column_to_rownames("external_gene_name") %>%
  select("Visit_01", "Visit_03", "Visit_05") %>%
  as.matrix()

# Assign a color to each flare_group
flare_groups <- unique(top_genes$flare_group)
predefined_colors <- RColorBrewer::brewer.pal(n = 12, name = "Set3") # Use "Set3" palette
flare_group_colors <- setNames(predefined_colors, flare_groups)


# Create a named list of placeholder ggplots for each group
# Import longituindal patterns 
library(ggplot2)
my_ggplots <- lapply(flare_groups, function(x){
  df_longit <- read_delim(file.path(tab_dir, "rna_seq", "longit_profs", paste0(x, ".csv")))

  longit_plt <- ggplot(df_longit, aes(x = visit, y = mean_expr, group = interaction(gene, skin_type), color = skin_type)) +
  geom_line(alpha = 0.3, linewidth = 0.5) +
  geom_smooth(aes(group = skin_type), se = FALSE, linewidth = 1.5) +
  scale_color_manual(values = SkinTypeCols) +
  #facet_wrap(~ skin_type, ncol = 1) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 14, hjust = 0.5)
  ) +
  labs(
    title = paste0("Flare Group: ", x, " (n=", nrow(df_longit), ")"),
    x = "Visit",
    y = "Scaled Expression"
  )

  out <- 
  longit_plt + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  theme(
    plot.title = element_blank()
  ) +
  labs(y = "Scaled\nExpression")

  return(out)
})

# Prepare a vector for row splitting by flare_group
row_split <- top_genes$flare_group[match(rownames(hm_mat), top_genes$external_gene_name)]

# Color mapping for heatmap
col_fun <- circlize::colorRamp2(
  c(-4, -1, 0, 2, 4),
  c("darkblue", "blue", "white", "orange", "red")
)

# Annotation block for each flare_group, similar to example
row_anno <- rowAnnotation(
  flare_group = anno_block(
    gp = gpar(fill = flare_group_colors),
    panel_fun = function(index, levels) {
      group = levels[which(levels == row_split[index][1])]
      grid.rect(gp = gpar(fill = flare_group_colors[group], col = "black"))
      group = gsub("_", "\n", group)
      grid.text(group, 0.5, 0.5, gp = gpar(col = "black", fontsize = 10))
    },
    width = unit(2.5, "cm")
  )
)

# Create a list of grobs for each group
my_grobs <- lapply(my_ggplots, function(p) grid::grid.grabExpr(print(p)))

# Set up right annotation with one slice per group, fixed height for each ggplot
right_anno <- rowAnnotation(
  gg = anno_empty(
    border = FALSE,
    width = unit(3, "in"),
    height = unit(length(flare_groups), "cm")
  ),
  show_annotation_name = FALSE
)

ht <- Heatmap(
  hm_mat,
  name = "log2FC",
  col = col_fun,
  heatmap_legend_param = list(
    direction = "horizontal"
  ),
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 8),
  show_column_names = TRUE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  left_annotation = row_anno,
  right_annotation = right_anno,
  row_names_side = "left",
  row_split = row_split,
  row_title = "Genes",
  column_title = "Visit"
)

# Make the rest of the plot --------------------------------------------------------- 

#Cyto 
cyto_figs <- read_rds(file.path(fig_dir, "cytokines", "cyto_figs.rds"))
cyto_corr_figs <- read_rds(file.path(fig_dir, "cytokines", "cyto_corr_figs.rds"))

lay <- rbind(
  c(1,1,2,2,2,2),
  c(1,1,2,2,2,2),
  c(3,3,2,2,2,2),
  c(3,3,2,2,2,2),
  c(4,4,4,4,5,5), 
  c(4,4,4,4,5,5)
)

#Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

g <- list(
  rna_figs$rna_seq_figs$de_updown,
  #Heatmap with annotations
  grid.grabExpr({
    draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
    for (i in seq_along(flare_groups)) {
      decorate_annotation("gg", slice = i, {
        grid.draw(my_grobs[[i]])
      })
    }
  }),
  rna_figs[["rna_venn_flare"]], 
  cyto_figs[["longitudinal_profiles"]], 
  grid.grabExpr(draw(cyto_corr_figs[["LE_flare"]]))
)

p.final <- arrangeGrob(grobs = g, layout_matrix = lay)

p <- as_ggplot(p.final) +
  cowplot::draw_plot_label(
    label = c("A", "B", "C", "D", "E"),
    x = c(0, 0, 0.3, 0, 0.65), 
    y = c(1, 0.66, 1, 0.33, 0.335)
  )

ggsave(filename = file.path(fig_dir, "Fig3_Manu_NoIDs.png"),
       p, width = 14, height = 15, bg = "white")
