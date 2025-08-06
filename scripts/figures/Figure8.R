#-----------------------------------------------------------------------
# Figure 7. RNA-features tolerant to treatment with corticosteroids
#------------------------------------------------------------------------
# configure directories, load libraries and base functions
source(file.path(here::here(), "/scripts/00_config.R"))


df_rna_all <- read_delim(file.path(tab_dir, "rna_seq", "DESeq_LEvsNL_all.csv"))
df_rna_sig <- read_delim(file.path(tab_dir, "rna_seq", "DESeq_LEvsNL_sig.csv"))

gene_info <- read_delim(file_paths[["gene_list"]])

# I would like to identify genes which are significant across the entire flare
# and entire treatment period (suggesting that they don't respond to treatment)

potential_unresponsive <- df_rna_sig %>% 
  group_by(feature) %>% 
  tally() %>%  
  filter(n==6) %>% pull(feature)

library(broom)

unresponsive <- df_rna_sig %>% 
  filter(feature %in% potential_unresponsive) %>% 
  mutate(visit = as.numeric(gsub("Visit_","", visit))) %>%
  filter(visit>=5) %>%
  group_by(feature) %>% 
  nest() %>% 
  mutate(
    model = map(data, ~ lm(log2FoldChange ~ visit, data = .x)),  # Fit model
    tidied = map(model, tidy)  # Extract coefficients
  ) %>%
  select(feature, tidied) %>%
  unnest(tidied) %>% 
  filter(p.value > 0.1 & term == "visit") %>% 
  left_join(gene_info , by = c("feature" = "ensembl_gene_id"))

plt_unresponsive <-
df_rna_all %>%
  left_join(gene_info, by = c("feature" = "ensembl_gene_id")) %>%
  mutate(
    # Create gene groups for faceting with more specific categories
    gene_group = case_when(
      # Keep original categories
      grepl("^KRT[0-9]+", external_gene_name) ~ "Keratins",
      grepl("LCE", external_gene_name) ~ "Late Cornified Envelope",
      grepl("^S100", external_gene_name) ~ "S100 Proteins",  
      grepl("^DEF", external_gene_name) ~ "Defensins",
      
      # Skin barrier related genes
      external_gene_name %in% c(
        "SPRR2A", "SPRR2B", "SPRR2G", "SPINK1", "HRNR",
        "AQP5", "PI3", "SERPINB3", "SERPINB4"
      ) ~ "Other Skin Barrier Genes",
      
      # Inflammation related genes
      external_gene_name %in% c(
        "OASL", "IFI6", "IL36A", "CD1B", "WNT5A", 
        "CRABP1", "LGALS9B"
      ) ~ "Other Inflammation Genes",
      
      # Remaining genes go into Other category
      TRUE ~ "Other"
    ),
    # Flag unresponsive genes
    unresponsive = feature %in% unresponsive$feature,
    # Create a variable for x-position of labels (only for the last point)
    is_last_point = (visit == "Visit_10")
  ) %>%
  # Filter to only include unresponsive genes or genes in specific groups
  filter(unresponsive == TRUE | gene_group != "Other") %>%
  # Create the plot
  ggplot(aes(
    x = as.numeric(gsub("Visit_", "", visit)), 
    y = log2FoldChange, 
    group = feature,
    # Use different line styles and colors based on responsiveness
    color = unresponsive,
    alpha = unresponsive,
    linewidth = unresponsive,
    linetype = unresponsive
  )) +
  # Facets are now handled at the end of the code with ordering
  # (This line is no longer needed as we'll add an improved facet_wrap at the end)
  
  # Add lines for all genes
  geom_line() +
  # Add labels only for unresponsive genes and only at the last point
  geom_text_repel(
    data = . %>% filter(unresponsive == TRUE & is_last_point),
    aes(label = external_gene_name),
    size = 4,
    hjust = 0,
    nudge_x =3,
    direction = "y",
    segment.size = 0.2,
    segment.color = "grey50",
    box.padding = 0.3,
    point.padding = 0.5,
    max.overlaps = 20
  ) +
  # Add vertical line to separate flare and treatment periods
  geom_vline(xintercept = 5.5, linetype = "dashed", color = "gray60") +
  # Add line to show L2FC cutoffs
  geom_hline(yintercept = c(-1.5,1.5), linetype = "dashed")+
  geom_hline(yintercept = 0, linetype = "solid")+

  # Customize scales
  scale_color_manual(
    values = c("FALSE" = "gray70", "TRUE" = "#d01816"),
    name = "Unresponsive to\nTreatment"
  ) +
  scale_alpha_manual(
    values = c("FALSE" = 0.3, "TRUE" = 0.9),
    guide = "none"
  ) +
  scale_linewidth_manual(
    values = c("FALSE" = 0.5, "TRUE" = 1),
    guide = "none"
  ) +
  scale_linetype_manual(
    values = c("FALSE" = "solid", "TRUE" = "solid"),
    guide = "none"
  ) +
  # Axes labels and title
  labs(
    x = "Visit",
    y = "Log2 Fold Change (LE vs NL)",
    title = "Gene Expression Patterns Unresponsive to Corticosteroid Treatment",
    subtitle = "Highlighted genes show persistent differential expression throughout both flare and treatment periods",
    caption = "Genes are categorized by function. Red lines indicate genes that maintain differential expression despite treatment."
  ) +
  # Add annotations for flare and treatment periods
  annotate("text", x = 3, y = Inf, label = "Flare", vjust = -0.5, hjust = 0.5, size = 3.5) +
  annotate("text", x = 8, y = Inf, label = "Treatment", vjust = -0.5, hjust = 0.5, size = 3.5) +
  # Theme customization
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = "gray80", size = 0.5),
    legend.position = "bottom",
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(size = 12, face = "bold"),
    plot.subtitle = element_text(size = 10, color = "gray30"),
    axis.title = element_text(size = 10),
    legend.title = element_text(size = 9),
    # Make facet wrapping adjust for more groups
    panel.spacing = unit(1, "lines")
  ) + 
  # Add a factor ordering to control the display order of facets
  scale_x_continuous(breaks = c(1, 3, 5, 6, 8, 10)) +
  facet_wrap(~ factor(gene_group, levels = c(
    "Keratins", 
    "Late Cornified Envelope", 
    "S100 Proteins", 
    "Defensins",
    "Other Skin Barrier Genes",
    "Other Inflammation Genes",
    "Other"
  )), ncol = 3)

# Note: This code requires the 'ggrepel' package for non-overlapping labels
# If not already loaded, add: library(ggrepel)

write_csv(unresponsive, file.path(tab_dir, "rna_seq", "unresponsive.csv"))
ggsave(file.path(fig_dir, "rna", "plt_unresponsive.png"), plt_unresponsive, width = 12, height = 12, units = "in", bg = "white")