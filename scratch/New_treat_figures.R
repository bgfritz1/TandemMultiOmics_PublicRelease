#-----------------------
# New Treatment Figures
#------------------------
source("scripts/00_config.R")

# Import data 
rna_de_all <- read_delim(file.path(tab_dir, "rna_seq", "DESeq_LEvsNL_all.csv"))
go_results <- read_delim(file.path(tab_dir, "rna_seq", "enrichment_results.csv"))
df_longit_groups <- read_delim(file.path(tab_dir, "rna_seq", "df_longit_features.csv"))
inflammatory_genes <- read_delim("scratch/ADinflammatorygenes.txt")
gene_ids <- read_delim("data/20240522_AllGenes.csv")
rna <- read_delim(file.path(tab_dir, "01_rna_counts.csv"))
rna_vst <- read_delim(file.path(tab_dir, "rna_seq", "rna_normalized.csv"))
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))
rna_figs <- read_rds(file.path(fig_dir, "rna", "all_figs.rds"))

# ------------
# Plots 
# --------------

# VennDiagram - Treatment 
plt_venn_treat <- rna_figs[["rna_venn_treat"]]

#---------------------------------
# New RNA Heatmap
#----------------------------------

test <- rna_de_all %>% 
    left_join(df_longit_groups, by = "feature") %>% 
    mutate(
      treat_group = factor(treat_group, 
        levels = c(
          "Treat_SurpressedFast_Up",
          "Treat_SurpressedFast_Down",
          "Treat_SurpressedSlow_Up",
          "Treat_SurpressedSlow_Down",
          "Treat_ActivatedFast_Up",
          "Treat_ActivatedFast_Down",
          "Treat_ActivatedSlow_Up",
          "Treat_ActivatedSlow_Down",
          "Treat_Unaffected_Up",
          "Treat_Unaffected_Down",
          "Treat_Other",
          "Treat_Recurring_Up"
        )
      )
    ) %>% 
  left_join(gene_ids, by = c("feature" = "ensembl_gene_id")) %>% 
  select(external_gene_name, visit, treat_group, log2FoldChange) %>% 
  drop_na() %>% 
  pivot_wider(values_from = log2FoldChange, names_from = visit) %>% 
  group_by(treat_group, external_gene_name) %>%
  mutate(
    mean_treat_l2fc = mean(c(Visit_06, Visit_08, Visit_10))
  ) %>% 
  ungroup()

# Set total number of genes to select
total_genes <- 120

# Calculate proportional allocation with floor, and track remainders using unique genes
group_counts <- test %>%
  group_by(treat_group) %>%
  summarise(n = n_distinct(external_gene_name)) %>%
  mutate(
    prop = n / sum(n) * total_genes,
    n_select = floor(prop),
    remainder = prop - n_select
  )

# For each group, select top unique genes by mean_treat_l2fc
top_genes <- purrr::map2(
  group_counts$treat_group,
  group_counts$n_select,
  function(group, n_select) {
    if (grepl("Treat_(Surpressed|Activated)Fast", group)) {
      test %>%
        filter(treat_group == group) %>%
        mutate(diff_l2fc = Visit_06 - Visit_05) %>%
        arrange(desc(abs(diff_l2fc))) %>%
        slice_head(n = n_select)   
    } else if (grepl("Treat_(Surpressed|Activated)Slow", group)) {
      test %>%
        filter(treat_group == group) %>%
        mutate(diff_l2fc = Visit_08 - Visit_05) %>%
        arrange(desc(abs(diff_l2fc))) %>%
        slice_head(n = n_select)
    } else {
      test %>%
        filter(treat_group == group) %>%
        arrange(desc(mean_treat_l2fc)) %>%
        slice_head(n = n_select)
    }
  }
) %>% purrr::list_rbind()

# Filter out treat_groups with less than 7 genes and 'Treat_Other'
valid_groups <- top_genes %>%
  group_by(treat_group) %>%
  filter(n() >= 7) %>%
  pull(treat_group) %>%
  unique()

top_genes <- top_genes %>% 
  filter(treat_group %in% valid_groups) %>%
  filter(treat_group != "Treat_Other")

# Check the result
nrow(top_genes) # After filtering
length(unique(top_genes$external_gene_name)) # After filtering


# Prepare matrix for heatmap: genes as rows, visits as columns
hm_mat <- top_genes %>%
  select(external_gene_name, treat_group, contains("Visit")) %>%
  distinct() %>%
  tibble::column_to_rownames("external_gene_name") %>%
  select("Visit_05", "Visit_06", "Visit_08", "Visit_10") %>%
  as.matrix()

# Assign a color to each treat_group
treat_groups <- unique(top_genes$treat_group)
treat_group_colors <- setNames(
  circlize::rand_color(length(treat_groups), luminosity = "bright"),
  treat_groups
)

# Create a named list of placeholder ggplots for each group
# Import longituindal patterns 
my_ggplots <- lapply(rna_figs$rna_longit_figs$treat[treat_groups], function(x){
  x + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  theme(
    plot.title = element_blank()
  ) +
  labs(y = "Scaled\nExpression")
})

# Prepare a vector for row splitting by treat_group
row_split <- top_genes$treat_group[match(rownames(hm_mat), top_genes$external_gene_name)]

# Color mapping for heatmap
col_fun <- circlize::colorRamp2(
  c(-4, -1, 0, 2, 4),
  c("darkblue", "blue", "white", "orange", "red")
)

# Annotation block for each treat_group, similar to example
row_anno <- rowAnnotation(
  treat_group = anno_block(
    gp = gpar(fill = treat_group_colors),
    panel_fun = function(index, levels) {
      group = levels[which(levels == row_split[index][1])]
      grid.rect(gp = gpar(fill = treat_group_colors[group], col = "black"))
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
    height = unit(length(treat_groups), "cm")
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
  show_column_names = TRUE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  left_annotation = row_anno,
  right_annotation = right_anno,
  row_names_side = "left",
  row_split = row_split,
  row_title = "Genes",
  column_title = "Main Longituindal Gene-Expression Patterns:\nTreatment (Log2FC, LE vs NL)"
)


draw(ht, heatmap_legend_side = "right", annotation_legend_side = "bottom")

# Add ggplots to the right annotation using decorate_annotation, one per group, fixed size
for (i in seq_along(treat_groups)) {
  decorate_annotation("gg", slice = i, {
    grid.draw(my_grobs[[i]])
  })
}

# Export the heatmap as a PNG file
png("scratch/treatheatmap_with_ggplots.png", width = 10, height = 12, units = "in", res = 300)
draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
for (i in seq_along(treat_groups)) {
  decorate_annotation("gg", slice = i, {
    grid.draw(my_grobs[[i]])
  })
}
dev.off()

# Plot the tolerant genes 

mat_unaffected <- test %>% 
  filter(grepl("Unaffected", treat_group)) %>%
  select(external_gene_name, treat_group, contains("Visit")) %>%
  distinct() %>%
  tibble::column_to_rownames("external_gene_name") %>%
  select("Visit_05", "Visit_06", "Visit_08", "Visit_10") %>%
  as.matrix() 

col_fun <- circlize::colorRamp2(
  c(-4, -1, 0, 2, 4),
  c("darkblue", "blue", "white", "orange", "red")
)

ht_unaffected <- Heatmap(
  mat_unaffected ,
  name = "log2FC",
  col = col_fun,
  heatmap_legend_param = list(
    direction = "horizontal"
  ),
  show_row_names = TRUE,
  show_column_names = TRUE,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  #left_annotation = row_anno,
  #right_annotation = right_anno,
  row_names_side = "left",
  #row_split = row_split,
  row_title = "Genes",
  column_title = "Treatment tolerant genes\n(Log2FC, LE vs NL)", 
  show_row_dend = FALSE
)


#------------------
# New RNA Treat Figure 
#-----------------
lay <- rbind(
  c(1,1,1,1,2,2),
  c(1,1,1,1,2,2),
  c(1,1,1,1,2,2),
  c(1,1,1,1,2,2),
  c(1,1,1,1,2,2)
)

#Default margins
margin <- theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))

g <- list(
  #rna_figs$rna_venn_treat,
  #Heatmap with annotations
  grid.grabExpr({
    draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
    for (i in seq_along(treat_groups)) {
      decorate_annotation("gg", slice = i, {
        grid.draw(my_grobs[[i]])
      })
    }
  }),
  grid.grabExpr({
    draw(ht_unaffected, heatmap_legend_side = "bottom")
    }
  )
)

p.final <- arrangeGrob(grobs = g, layout_matrix = lay)

p <- as_ggplot(p.final) +
  cowplot::draw_plot_label(
    label = c("A", "B"),
    x = c(0, 0.72), 
    y = c(1, 1)
  )

ggsave(filename = file.path("scratch/", "rna_fig_treat.png"),
       p, width = 14, height = 14, bg = "white")