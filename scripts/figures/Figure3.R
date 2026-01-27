#------------------------------------------------------------------------------
# Generate Figures from RNA-seq data
#------------------------------------------------------------------------------

# Setup -----------------------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))
source(paste0(here::here(), "/scripts/figures/FigureFunctions.R"))
#------------------------------------------------------------------------------

# Plotting Functions -----------------------------------------------------------

#' Generate Publication-Quality RNA-seq Figures for Atopic Dermatitis Study
#' 
#' This function creates a comprehensive set of figures for RNA-seq analysis results,
#' including QC metrics, sample variability, differential expression, and longitudinal
#' patterns of gene expression in atopic dermatitis samples.
#' 
#' @param rna_counts Normalized RNA count data (genes as rows, samples as columns)
#' @param metadata Sample metadata with study_id, visit, skin_type, etc.
#' @param deseq_results DESeq2 results list from analyzeRNAseq function
#' @param longit_features Longitudinal feature grouping data
#' @param out_dir Directory to save figures
#' @param height Figure height in inches
#' @param width Figure width in inches
#' @param dpi Resolution for saved figures
#' 
#' @return List of ggplot objects for individual figures
#' 
#' @importFrom ggplot2 ggplot aes geom_point geom_boxplot geom_text geom_tile theme_minimal
#' @importFrom cowplot plot_grid
#' @importFrom PCAtools pca biplot
#' @importFrom pheatmap pheatmap
#' @importFrom RColorBrewer brewer.pal
#' @importFrom reshape2 melt
#' @importFrom ComplexHeatmap Heatmap HeatmapAnnotation
#' @importFrom circlize colorRamp2
#' @importFrom dplyr filter mutate group_by summarize select arrange
#' @importFrom tidyr pivot_longer pivot_wider
#' @importFrom ggrepel geom_text_repel

makeRNAseqFigures <- function(rna_counts, 
                              meta, 
                              deseq_summary,
                              deseq_res, 
                              longit_features,
                              out_dir = "./figures",
                              height = 8,
                              width = 11,
                              dpi = 300) {
  
  # Create output directory if it doesn't exist
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  # Initialize list to store individual figures
  figures <- list()
  
  # --------------------------------------------------------------------------
  # 1. Sample QC and Variability Assessment - PCA
  # --------------------------------------------------------------------------
  
  # Generate VST-transformed data for visualization (if not already transformed)
  if (is.null(attr(rna_counts, "vst"))) {
    message("VST transforming count data...")
    vst_counts <- DESeq2::vst(as.matrix(rna_counts))
  } else {
    vst_counts <- rna_counts
  }
  
  # Prepare metadata for PCA
  pca_meta <- meta[colnames(vst_counts),]
  
  # Create PCA plots
  message("Generating PCA plots...")
  p <- PCAtools::pca(vst_counts, metadata = pca_meta)
  
  # PCA by Skin Type
  fig_pca_skin <- PCAtools::biplot(p, 
                                   colby = "skin_type", 
                                   legendPosition = "right",
                                   lab = NULL,
                                   pointSize = 3,
                                   title = "PCA - Sample Clustering by Skin Type",
                                   colkey = SkinTypeCols) +
    theme_minimal(base_size = 12) +
    theme(legend.title = element_text(size = 10),
          legend.text = element_text(size = 9),
          plot.title = element_text(size = 14, hjust = 0.5))
  
  # PCA by Visit
  fig_pca_visit <- PCAtools::biplot(p, 
                                    colby = "visit", 
                                    legendPosition = "right",
                                    lab = NULL,
                                    pointSize = 3,
                                    title = "PCA - Sample Clustering by Visit",
                                    colkey = VisitCols) +
    theme_minimal(base_size = 12) +
    theme(legend.title = element_text(size = 10),
          legend.text = element_text(size = 9),
          plot.title = element_text(size = 14, hjust = 0.5))
  
  # PCA by Study Period
  fig_pca_period <- PCAtools::biplot(p, 
                                     colby = "study_period", 
                                     legendPosition = "right",
                                     lab = NULL,
                                     pointSize = 3,
                                     title = "PCA - Sample Clustering by Study Period",
                                     colkey = StudyPeriodCols) +
    theme_minimal(base_size = 12) +
    theme(legend.title = element_text(size = 10),
          legend.text = element_text(size = 9),
          plot.title = element_text(size = 14, hjust = 0.5))
  
  # Store PCA plots
  figures$pca_skin <- fig_pca_skin
  figures$pca_visit <- fig_pca_visit
  figures$pca_period <- fig_pca_period
  
  # --------------------------------------------------------------------------
  # 2. Sample Correlation Heatmap
  # --------------------------------------------------------------------------
  
  message("Generating sample correlation heatmap...")
  
  # Calculate sample-to-sample correlations
  sample_cor <- cor(vst_counts)
  
  # Create annotation for heatmap
  sample_annot <- meta[colnames(sample_cor), c("skin_type", "visit", "study_period")]
  
  # Generate heatmap
  cor_colors <- colorRampPalette(c("navy", "white", "firebrick3"))(100)
  
  # Use pheatmap for the correlation heatmap
  fig_sample_cor <- pheatmap::pheatmap(
    sample_cor,
    annotation_col = sample_annot,
    annotation_colors = list(
      skin_type = SkinTypeCols,
      visit = VisitCols,
      study_period = StudyPeriodCols
    ),
    show_rownames = FALSE,
    show_colnames = FALSE,
    main = "Sample-to-Sample Correlation",
    color = cor_colors,
    border_color = NA,
    clustering_method = "ward.D2",
    silent = TRUE
  )
  
  figures$sample_cor <- fig_sample_cor
  
  # --------------------------------------------------------------------------
  # 3. Differential Expression Statistics
  # --------------------------------------------------------------------------
  
  message("Generating differential expression visualizations...")
  
 
  # Create DE summary barplot
  fig_de_summary <- ggplot(deseq_summary, aes(x = comparison, y = n_total)) +
    geom_bar(stat = "identity", aes(fill = comparison), alpha = 0.8) +
    geom_text(aes(label = n_total), vjust = -0.5, size = 3) +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
          legend.position = "none",
          plot.title = element_text(size = 14, hjust = 0.5)) +
    labs(title = "Differentially Expressed Genes", 
         x = NULL, 
         y = "Number of DE Genes",
         caption = paste0("FDR < 0.05, |log2FC| > 1")) +
    scale_fill_brewer(palette = "Set2")
  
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
  
  figures$de_summary <- fig_de_summary
  figures$de_updown <- fig_de_updown
  
  # --------------------------------------------------------------------------
  # 4. Longitudinal Pattern Visualization
  # --------------------------------------------------------------------------
  
  message("Generating longitudinal pattern visualizations...")
  
  # Aggregate longitudinal groups for visualization
  longit_summary <- longit_features %>%
    drop_na(flare_group, treat_group) %>%
    group_by(flare_group) %>%
    summarize(count = n()) %>%
    arrange(desc(count))
  
  treat_summary <- longit_features %>%
    drop_na(flare_group, treat_group) %>%
    group_by(treat_group) %>%
    summarize(count = n()) %>%
    arrange(desc(count))
  
  # Visualize flare period patterns
  fig_flare_patterns <- ggplot(longit_summary, aes(x = reorder(flare_group, count), y = count)) +
    geom_bar(stat = "identity", aes(fill = count), alpha = 0.8) +
    geom_text(aes(label = count), hjust = -0.2, size = 3) +
    coord_flip() +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none",
          plot.title = element_text(size = 14, hjust = 0.5)) +
    labs(title = "Longitudinal Gene Expression Patterns - Flare Period", 
         x = NULL, 
         y = "Number of Genes") +
    scale_fill_viridis_c()
  
  # Visualize treatment period patterns
  fig_treat_patterns <- ggplot(treat_summary, aes(x = reorder(treat_group, count), y = count)) +
    geom_bar(stat = "identity", aes(fill = count), alpha = 0.8) +
    geom_text(aes(label = count), hjust = -0.2, size = 3) +
    coord_flip() +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none",
          plot.title = element_text(size = 14, hjust = 0.5)) +
    labs(title = "Longitudinal Gene Expression Patterns - Treatment Period", 
         x = NULL, 
         y = "Number of Genes") +
    scale_fill_viridis_c()
  
  figures$flare_patterns <- fig_flare_patterns
  figures$treat_patterns <- fig_treat_patterns
  
  # --------------------------------------------------------------------------
  # 5. Expression Heatmap of Top Genes
  # --------------------------------------------------------------------------
  
  message("Generating expression heatmap of top DE genes...")
  
  # Get top DE genes across visits
  all_de_genes <- deseq_res %>%
    group_by(feature) %>%
    summarize(max_lfc = max(abs(log2FoldChange))) %>%
    arrange(desc(max_lfc)) %>%
    slice_head(n = 50) %>%
    pull(feature)
  
  # Extract expression data for these genes
  top_genes_expr <- vst_counts[all_de_genes, ]
  
  # Scale by row for better visualization
  top_genes_expr_scaled <- t(scale(t(top_genes_expr)))
  
  # Create annotation for the heatmap
  col_annot <- HeatmapAnnotation(
    Skin_Type = meta[colnames(top_genes_expr), "skin_type"],
    Visit = meta[colnames(top_genes_expr), "visit"],
    Period = meta[colnames(top_genes_expr), "study_period"],
    col = list(
      Skin_Type = SkinTypeCols,
      Visit = VisitCols,
      Period = StudyPeriodCols
    )
  )
  
  # Create the heatmap
  col_fun <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
  
  plt_heatmap <- Heatmap(
    top_genes_expr_scaled,
    name = "Z-score",
    col = col_fun,
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    show_row_names = FALSE,
    show_column_names = FALSE,
    column_title = "Top 50 DE Genes Expression Pattern",
    column_title_gp = gpar(fontsize = 14),
    top_annotation = col_annot,
    border = TRUE
  )
  
  # Save the heatmap separately
  png(file.path(out_dir, "heatmap_top_genes.png"), width = width * 100, height = height * 100, res = dpi)
  draw(plt_heatmap)
  dev.off()
  
  figures$plt_heatmap <- plt_heatmap
  
  # --------------------------------------------------------------------------
  # 6. Create Main Composite Figure
  # --------------------------------------------------------------------------
  
  message("Creating composite main figure...")
  
  # Convert pheatmap to a grob
  fig_sample_cor_grob <- ggplotify::as.grob(fig_sample_cor)
  
  # First row: PCA plots
  pca_row <- plot_grid(
    fig_pca_skin, fig_pca_visit, fig_pca_period,
    nrow = 1,
    rel_widths = c(1, 1, 1.2),
    labels = c("A", "B", "C"),
    label_size = 12
  )
  
  # Second row: DE stats and longitudinal patterns
  de_row <- plot_grid(
    fig_de_updown, fig_flare_patterns, fig_treat_patterns,
    nrow = 1,
    rel_widths = c(1.2, 1, 1),
    labels = c("D", "E", "F"),
    label_size = 12
  )
  
  # Create the combined figure (without heatmap)
  main_fig <- plot_grid(
    pca_row, de_row,
    nrow = 2,
    rel_heights = c(1, 1),
    labels = NULL
  )
  
  # Save the main figure
  ggsave(
    file.path(out_dir, "main_figure_rna.png"),
    main_fig,
    width = width,
    height = height,
    dpi = dpi
  )
  
  # Also save individual figures
  ggsave(file.path(out_dir, "pca_skin_type.png"), fig_pca_skin, width = 6, height = 5, dpi = dpi)
  ggsave(file.path(out_dir, "pca_visit.png"), fig_pca_visit, width = 6, height = 5, dpi = dpi)
  ggsave(file.path(out_dir, "pca_period.png"), fig_pca_period, width = 6, height = 5, dpi = dpi)
  ggsave(file.path(out_dir, "de_summary.png"), fig_de_summary, width = 7, height = 5, dpi = dpi)
  ggsave(file.path(out_dir, "de_updown.png"), fig_de_updown, width = 7, height = 5, dpi = dpi)
  ggsave(file.path(out_dir, "flare_patterns.png"), fig_flare_patterns, width = 7, height = 6, dpi = dpi)
  ggsave(file.path(out_dir, "treat_patterns.png"), fig_treat_patterns, width = 7, height = 6, dpi = dpi)
  
  # Save correlation heatmap separately
  png(file.path(out_dir, "sample_correlation.png"), width = 18, height = 18, units = "cm", res = dpi)
  print(fig_sample_cor)
  dev.off()
  
  message("Figures saved to: ", out_dir)
  
  return(figures)
}


#' Create a Longitudinal Gene Expression Profile Visualization
#'
#' @param rna_counts Normalized RNA count data (genes as rows, samples as columns)
#' @param meta Sample metadata with study_id, visit, skin_type, etc.
#' @param longit_features Longitudinal feature grouping data
#' @param out_dir Directory to save figures
#' @param height Figure height in inches
#' @param width Figure width in inches
#' @param dpi Resolution for saved figures
#'
#' @return List of ggplot objects for longitudinal expression plots
#'
makeLongitudinalProfiles <- function(rna_counts,
                                    meta,
                                    longit_features,
                                    out_dir = "./figures/longitudinal",
                                    height = 8,
                                    width = 10,
                                    dpi = 300) {
  
  # Create output directory if it doesn't exist
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  # Initialize list to store plots
  profile_plots <- list()
  profile_plot_data <- list()
  
  # Ensure we have VST-transformed data
  if (is.null(attr(rna_counts, "vst"))) {
    message("VST transforming count data...")
    vst_counts <- DESeq2::vst(as.matrix(rna_counts))
  } else {
    vst_counts <- rna_counts
  }
  
  # Get list of longitudinal pattern groups
  flare_groups <- unique(longit_features$flare_group)
  treat_groups <- unique(longit_features$treat_group)
  
  # Function to create profile plot for a group
  create_profile_plot <- function(group_name, group_type) {
    # Get genes for this group
    if (group_type == "flare") {
      group_genes <- longit_features %>%
        filter(flare_group == group_name) %>%
        pull(feature)
    } else {
      group_genes <- longit_features %>%
        filter(treat_group == group_name) %>%
        pull(feature)
    }
    
    # Limit to top genes if group is large
    if (length(group_genes) > 50) {
      group_genes <- group_genes[1:50]
    }
    
    # Skip if no genes in group
    if (length(group_genes) == 0) {
      return(NULL)
    }
    
    # Get expression data for these genes
    group_expr <- vst_counts[group_genes, ]
    
    # Scale by row for better visualization
    group_expr_scaled <- t(scale(t(group_expr)))
    
    # Convert to long format for plotting
    expr_long <- as.data.frame(group_expr_scaled) %>%
      rownames_to_column("gene") %>%
      pivot_longer(-gene, names_to = "sample", values_to = "expression") %>%
      left_join(meta %>% rownames_to_column("sample"), by = "sample") %>%
      filter(!is.na(visit), !is.na(skin_type))
    
    # Calculate average expression per visit and skin type
    expr_avg <- expr_long %>%
      group_by(gene, visit, skin_type) %>%
      summarize(mean_expr = mean(expression, na.rm = TRUE), .groups = "drop") %>%
      mutate(visit = factor(visit, levels = c("01", "03", "05", "06", "08", "10")))
    
    dir.create(file.path(tab_dir, "rna_seq", "longit_profs"), recursive = TRUE, showWarnings = FALSE)
    write_csv(expr_avg, file.path(tab_dir, "rna_seq", "longit_profs", paste0(group, ".csv")))

    # Create the profile plot
    plot <- ggplot(expr_avg, aes(x = visit, y = mean_expr, group = interaction(gene, skin_type), color = skin_type)) +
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
        title = paste0(group_type, " Group: ", group_name, " (n=", length(group_genes), ")"),
        x = "Visit",
        y = "Scaled Expression"
      )
    
    # Add vertical line to separate flare and treatment periods
    if (group_type == "flare") {
      plot <- plot + geom_vline(xintercept = 3.5, linetype = "dashed", color = "gray50")
    } else {
      plot <- plot + geom_vline(xintercept = 1.5, linetype = "dashed", color = "gray50")
    }
    
    return(plot)
  }
  
  # Create profile plots for flare groups
  message("Creating profile plots for flare groups...")
  flare_plots <- list()
  for (group in flare_groups) {
    if (group != "Flare_Other") {  # Skip the "Other" category
      plot <- create_profile_plot(group, "flare")
      if (!is.null(plot)) {
        flare_plots[[group]] <- plot
        ggsave(
          file.path(out_dir, paste0("profile_flare_", group, ".png")),
          plot,
          width = width / 2,
          height = height / 2,
          dpi = dpi
        )
      }
    }
  }
  
  # Create profile plots for treatment groups
  message("Creating profile plots for treatment groups...")
  treat_plots <- list()
  for (group in treat_groups) {
    if (group != "Treat_Other") {  # Skip the "Other" category
      plot <- create_profile_plot(group, "treat")
      if (!is.null(plot)) {
        treat_plots[[group]] <- plot
        ggsave(
          file.path(out_dir, paste0("profile_treat_", group, ".png")),
          plot,
          width = width / 2,
          height = height / 2,
          dpi = dpi
        )
      }
    }
  }
  
  # Combine the most interesting/populated groups for a main figure
  message("Creating combined profile plot figure...")
  
  # Get top 4 flare groups and top 4 treatment groups by gene count
  top_flare_groups <- longit_features %>%
    filter(flare_group != "Flare_Other") %>%
    group_by(flare_group) %>%
    summarize(count = n()) %>%
    arrange(desc(count)) %>%
    head(4) %>%
    pull(flare_group)
  
  top_treat_groups <- longit_features %>%
    filter(treat_group != "Treat_Other") %>%
    group_by(treat_group) %>%
    summarize(count = n()) %>%
    arrange(desc(count)) %>%
    head(4) %>%
    pull(treat_group)
  
  # Combine top flare plots
  top_flare_plots <- flare_plots[top_flare_groups]
  combined_flare <- plot_grid(
    plotlist = top_flare_plots,
    ncol = 2,
    nrow = 2,
    labels = LETTERS[1:4],
    label_size = 12
  )
  
  # Combine top treatment plots
  top_treat_plots <- treat_plots[top_treat_groups]
  combined_treat <- plot_grid(
    plotlist = top_treat_plots,
    ncol = 2,
    nrow = 2,
    labels = LETTERS[5:8],
    label_size = 12
  )
  
  # Combine flare and treatment plots
  combined_profiles <- plot_grid(
    combined_flare,
    combined_treat,
    ncol = 1,
    nrow = 2,
    rel_heights = c(1, 1)
  )
  
  # Save combined figure
  ggsave(
    file.path(out_dir, "combined_expression_profiles.png"),
    combined_profiles,
    width = width,
    height = height,
    dpi = dpi
  )
  
  # Store all plots in the return list
  profile_plots$flare <- flare_plots
  profile_plots$treat <- treat_plots
  profile_plots$combined <- combined_profiles
  
  message("Longitudinal profile plots saved to: ", out_dir)
  
  return(profile_plots)
}

#' Create Volcano Plots for DE Results
#'
#' @param deseq_results DESeq2 results list from analyzeRNAseq function
#' @param out_dir Directory to save figures
#' @param height Figure height in inches
#' @param width Figure width in inches
#' @param dpi Resolution for saved figures
#'
#' @return List of ggplot objects for volcano plots
#'
makeVolcanoPlots <- function(deseq_results,
                             gene_annotations = NULL,
                             out_dir,
                             height = 6,
                             width = 7,
                             dpi = 300) {
  
  # Create output directory if it doesn't exist
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  # Initialize list to store volcano plots
  volcano_plots <- list()
  
  # Process each visit comparison
  for (comp_name in unique(deseq_results$visit)) {
    # Get data for this comparison
    de_data <- deseq_results %>% filter(visit == comp_name)
    
    # Add column for significance
    de_data <- de_data %>%
      mutate(significant = ifelse(padj < 0.05 & abs(log2FoldChange) > 1, "Significant", "Not Significant"),
             expression = case_when(
               padj < 0.05 & log2FoldChange > 1 ~ "Upregulated",
               padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
               TRUE ~ "Not Significant"
             ))
    
    # Get top genes for labeling (top 15 up and down)
    top_genes_up <- de_data %>%
      filter(padj < 0.05 & log2FoldChange > 1) %>%
      arrange(desc(log2FoldChange)) %>%
      head(15) %>%
      pull(feature)
    
    top_genes_down <- de_data %>%
      filter(padj < 0.05 & log2FoldChange < -1) %>%
      arrange(log2FoldChange) %>%
      head(15) %>%
      pull(feature)
    
    top_genes <- c(top_genes_up, top_genes_down)
    
    # Add gene symbols if annotations are provided
    if (!is.null(gene_annotations)) {
      de_data <- de_data %>%
        left_join(gene_annotations, by = c("feature" = "ensembl_gene_id")) %>%
        mutate(gene_label = ifelse(feature %in% top_genes, 
                                   ifelse(!is.na(external_gene_name), 
                                          external_gene_name, 
                                          feature), 
                                   NA))
    } else {
      de_data <- de_data %>%
        mutate(gene_label = ifelse(feature %in% top_genes, feature, NA))
    }
    
    # Create volcano plot
    volcano_plot <- ggplot(de_data, aes(x = log2FoldChange, y = -log10(padj))) +
      geom_point(aes(color = expression), alpha = 0.7, size = 1) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50") +
      geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray50") +
      geom_text_repel(
        aes(label = gene_label),
        max.overlaps = 30,
        size = 3,
        box.padding = 0.3,
        point.padding = 0.2,
        segment.color = "gray50",
        segment.size = 0.2,
        seed = 42
      ) +
      scale_color_manual(values = c(
        "Upregulated" = "#d01816",
        "Downregulated" = "#13c0be",
        "Not Significant" = "gray80"
      )) +
      labs(
        title = paste("Volcano Plot -", comp_name),
        subtitle = paste0(
          "Up: ", sum(de_data$expression == "Upregulated"), ", ",
          "Down: ", sum(de_data$expression == "Downregulated")
        ),
        x = "log2 Fold Change (LE vs NL)",
        y = "-log10 adjusted p-value",
        color = "Expression"
      ) +
      theme_minimal(base_size = 12) +
      theme(
        legend.position = "right",
        plot.title = element_text(size = 14, hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5)
      )
    
    # Store plot
    volcano_plots[[comp_name]] <- volcano_plot
    
    # Save plot
    ggsave(
      file.path(out_dir, paste0("volcano_", comp_name, ".png")),
      volcano_plot,
      width = width,
      height = height,
      dpi = dpi
    )
  }
  
  # Create combined figure of all volcano plots
  message("Creating combined volcano plot figure...")
  
  # Determine grid layout based on number of plots
  n_plots <- length(volcano_plots)
  n_cols <- min(3, n_plots)
  n_rows <- ceiling(n_plots / n_cols)
  
  # Create combined plot
  combined_volcano <- plot_grid(
    plotlist = volcano_plots,
    ncol = n_cols,
    nrow = n_rows,
    labels = LETTERS[1:n_plots],
    label_size = 12
  )
  
  # Save combined plot
  ggsave(
    file.path(out_dir, "combined_volcano_plots.png"),
    combined_volcano,
    width = width * n_cols / 2,
    height = height * n_rows / 2,
    dpi = dpi
  )
  
  message("Volcano plots saved to: ", out_dir)
  
  return(volcano_plots)
}

generateVenndiagram <- function(de_res, visits, out_dir, out_name, label_size=8, set_size=2, name="", 
                         colors=NULL, fill_alpha=0.5, stroke_size=0.5, legend_text_size = 2, 
                         legend_title_size=2,
                         width = 3, height = 4, dpi = 300) {

    if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  # Filter the data frame for specified visits
  # Group by visit and create a list of features for each visit
  # Convert to a named list using deframe()
  feat_list <- de_res %>%
    filter(visit %in% visits) %>%
    group_by(visit) %>%
    summarise(genes = list(feature), .groups = "drop") %>%
    deframe()
  
  # Use ggVennDiagram to create Venn diagram
  venn <- ggVennDiagram(feat_list, 
                      label_size = label_size,
                      set_size = set_size,
                      edge_size = stroke_size,
                      edge_lty = "solid",
                      label = "count",
                      label_alpha = 0, # Make inner labels transparent
                      set_color = "black") + 
    coord_equal(clip = "off")
  
  # If custom colors are provided, use them
  if (!is.null(colors)) {
    venn <- venn + 
      scale_fill_manual(values = alpha(colors, fill_alpha))
  } else {
    # Otherwise use a nice default color scheme
    venn <- venn + 
      scale_fill_gradient(low = alpha("#F8766D", fill_alpha), 
                          high = alpha("#00BFC4", fill_alpha))
  }
  
  # Convert to ggplot object and format
  final_plot <- ggplotify::as.ggplot(venn) +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, vjust = -0.5, size = 10, face = "bold"),
          plot.margin = margin(5, 5, 5, 5, "mm")) +
    labs(title = name)

  # Save combined plot
  ggsave(
    file.path(out_dir, out_name),
    final_plot,
    width = width,
    height = height,
    dpi = dpi
  )
  message(paste0("Venndiagrams saved to: ", file.path(out_dir, out_name)))
  return(final_plot)
}


#------------------------------------------------------------------------
# Main ------------------------------------------------------------------
#------------------------------------------------------------------------

rna_data <- read_rds(file.path(tab_dir, "rna_seq", "DESeq_LEvsNL.rds"))
meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv")) %>% column_to_rownames("sample")
rna_counts <- counts(rna_data)
deseq_summary <- read_delim(file.path(tab_dir, "rna_seq", "DESeq_summary.csv"))
longit_features <- read_delim(file.path(tab_dir, "rna_seq", "df_longit_features.csv"))
deseq_res_sig <- read_delim(file.path(tab_dir, "rna_seq", "DESeq_LEvsNL_sig.csv"))
deseq_res <- read_delim(file.path(tab_dir, "rna_seq", "DESeq_LEvsNL_all.csv"))

# Make Summary Figures and PCAs
rna_figures <- makeRNAseqFigures( 
  rna_counts,
  meta,
  deseq_summary,
  deseq_res_sig,
  longit_features, 
  out_dir = file.path(fig_dir, "rna/summary")
) 

# Generate additional volcano plots and longitudinal profiles as needed
volcano_plots <- makeVolcanoPlots(
  deseq_results = deseq_res,
  out_dir = file.path(fig_dir, "rna/volcano")
)

# Make Longituindal plots for the groups
rna_longit_figs <- makeLongitudinalProfiles(
  rna_counts, 
  meta, 
  longit_features, 
  out_dir = file.path(fig_dir, "rna/longit")
)

# Make Venndiagrams for DE features for Flare and Treatment

rna_venn_flare <- generateVenndiagram(
  deseq_res_sig, 
  label_size = 4, 
  set_size = 4,
  visits = c("Visit_01", "Visit_03", "Visit_05"), 
  name = "DE genes: Flare", 
  out_dir = file.path(fig_dir, "rna/venn"),
  out_name = "rna_Venn_Flare.png")

rna_venn_treat <- generateVenndiagram(
  deseq_res_sig, 
  visits = c("Visit_06", "Visit_08", "Visit_10"), 
  name = "DE genes: Treatment", 
  out_dir = file.path(fig_dir, "rna/venn"),
  out_name = "rna_Venn_Treat.png")


# Export RNA figures as RDS

rna_figs_out <- list(
  rna_venn_flare = rna_venn_flare,
  rna_venn_treat = rna_venn_treat, 
  volcano_plots = volcano_plots, 
  rna_longit_figs = rna_longit_figs,
  rna_seq_figs = rna_figures 
)

write_rds(rna_figs_out, file.path(fig_dir, "rna", "all_figs.rds"))





























#OTHER STUFF ------------------------------------------------------------------

#' Create Volcano Plots for DE Results
#'
#' @param deseq_results DESeq2 results list from analyzeRNAseq function
#' @param out_dir Directory to save figures
#' @param height Figure height in inches
#' @param width Figure width in inches
#' @param dpi Resolution for saved figures
#'
#' @return List of ggplot objects for volcano plots
#'
makeVolcanoPlots <- function(deseq_results,
                             gene_annotations = NULL,
                             out_dir = "./figures/volcano",
                             height = 6,
                             width = 7,
                             dpi = 300) {
  
  # Create output directory if it doesn't exist
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  # Initialize list to store volcano plots
  volcano_plots <- list()
  
  # Process each visit comparison
  for (comp_name in names(deseq_results$res_LEvsNL)) {
    # Get data for this comparison
    de_data <- deseq_results$res_LEvsNL[[comp_name]]
    
    # Add column for significance
    de_data <- de_data %>%
      mutate(significant = ifelse(padj < 0.05 & abs(log2FoldChange) > 1, "Significant", "Not Significant"),
             expression = case_when(
               padj < 0.05 & log2FoldChange > 1 ~ "Upregulated",
               padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
               TRUE ~ "Not Significant"
             ))
    
    # Get top genes for labeling (top 15 up and down)
    top_genes_up <- de_data %>%
      filter(padj < 0.05 & log2FoldChange > 1) %>%
      arrange(desc(log2FoldChange)) %>%
      head(15) %>%
      pull(feature)
    
    top_genes_down <- de_data %>%
      filter(padj < 0.05 & log2FoldChange < -1) %>%
      arrange(log2FoldChange) %>%
      head(15) %>%
      pull(feature)
    
    top_genes <- c(top_genes_up, top_genes_down)
    
    # Add gene symbols if annotations are provided
    if (!is.null(gene_annotations)) {
      de_data <- de_data %>%
        left_join(gene_annotations, by = c("feature" = "ensembl_gene_id")) %>%
        mutate(gene_label = ifelse(feature %in% top_genes, 
                                   ifelse(!is.na(external_gene_name), 
                                          external_gene_name, 
                                          feature), 
                                   NA))
    } else {
      de_data <- de_data %>%
        mutate(gene_label = ifelse(feature %in% top_genes, feature, NA))
    }
    
    # Create volcano plot
    volcano_plot <- ggplot(de_data, aes(x = log2FoldChange, y = -log10(padj))) +
      geom_point(aes(color = expression), alpha = 0.7, size = 1) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50") +
      geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray50") +
      geom_text_repel(
        aes(label = gene_label),
        max.overlaps = 30,
        size = 3,
        box.padding = 0.3,
        point.padding = 0.2,
        segment.color = "gray50",
        segment.size = 0.2,
        seed = 42
      ) +
      scale_color_manual(values = c(
        "Upregulated" = "#d01816",
        "Downregulated" = "#13c0be",
        "Not Significant" = "gray80"
      )) +
      labs(
        title = paste("Volcano Plot -", comp_name),
        subtitle = paste0(
          "Up: ", sum(de_data$expression == "Upregulated"), ", ",
          "Down: ", sum(de_data$expression == "Downregulated")
        ),
        x = "log2 Fold Change (LE vs NL)",
        y = "-log10 adjusted p-value",
        color = "Expression"
      ) +
      theme_minimal(base_size = 12) +
      theme(
        legend.position = "right",
        plot.title = element_text(size = 14, hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5)
      )
    
    # Store plot
    volcano_plots[[comp_name]] <- volcano_plot
    
    # Save plot
    ggsave(
      file.path(out_dir, paste0("volcano_", comp_name, ".png")),
      volcano_plot,
      width = width,
      height = height,
      dpi = dpi
    )
  }
  
  # Create combined figure of all volcano plots
  message("Creating combined volcano plot figure...")
  
  # Determine grid layout based on number of plots
  n_plots <- length(volcano_plots)
  n_cols <- min(3, n_plots)
  n_rows <- ceiling(n_plots / n_cols)
  
  # Create combined plot
  combined_volcano <- plot_grid(
    plotlist = volcano_plots,
    ncol = n_cols,
    nrow = n_rows,
    labels = LETTERS[1:n_plots],
    label_size = 12
  )
  
  # Save combined plot
  ggsave(
    file.path(out_dir, "combined_volcano_plots.png"),
    combined_volcano,
    width = width * n_cols / 2,
    height = height * n_rows / 2,
    dpi = dpi
  )
  
  message("Volcano plots saved to: ", out_dir)
  
  return(volcano_plots)
}
