#-----------------------------------------------------------------------------
# UTILITY FUNCTIONS FOR FIGURE GENERATION
#-----------------------------------------------------------------------------


generate_heatmap <- function(data, column_title, name, cluster_cols = FALSE, 
                             cluster_rows = FALSE, row_clust_method = "ward.D2", 
                             fontsize = 8, color_scheme = c("#56B1F7", "#FEE08B", "#D73027"), 
                             column_title_rot = 35,
                             split_rows = NULL, num_breaks = 10, show_heatmap_legend = TRUE, cor_mat = FALSE) {
  max_value <- max(data, na.rm = TRUE)
  min_value <- min(data, na.rm = TRUE)
  
  # Create evenly spaced breakpoints for better color resolution
  break_points <- seq(min_value, max_value, length.out = num_breaks)
  
  if(isTRUE(cor_mat)) {break_points <- seq(-1, 1, length.out = num_breaks)}
  
  # Adjust the color scheme to match the number of breakpoints
  # Interpolate the color palette to match the number of breaks
  color_function <- circlize::colorRamp2(break_points, grDevices::colorRampPalette(color_scheme)(num_breaks))
  
  ComplexHeatmap::Heatmap(as.matrix(data), 
                          column_title = column_title, 
                          column_title_rot = column_title_rot,
                          name = name,
                          cluster_columns = cluster_cols, 
                          cluster_rows = cluster_rows, 
                          clustering_method_rows = row_clust_method, 
                          row_names_gp = gpar(fontsize = fontsize), 
                          column_names_rot = 75,
                          column_names_gp = gpar(fontsize = fontsize), 
                          col = color_function,
                          show_heatmap_legend = show_heatmap_legend,
                          split = split_rows)
}

save_plot_as_pdf <- function(plot, filename, width = 8, height = 5) {
  pdf(file.path(fig_dir, filename), width = width, height = height)
  if (inherits(plot, "gg")) { #if ggplot
    print(plot)
  } else { #if heatmap 
    draw(plot)
  }
  dev.off()
}

save_plot_as_png <- function(plot, filename, width = 8, height = 5) {
  png(file.path(fig_dir, filename), width = width, height = height, res = 300, units = "in")
  if (inherits(plot, "gg")) { #if ggplot
    print(plot)
  } else { #if heatmap 
    draw(plot)
  }
  dev.off()
}

generate_pca_plot <- function(pca_result, title, legend_labels, skin_type_colors, fig_padding = 10) {
  biplot(pca_result, colby = "skin_type", shape = "study_period", lab = "",
         colkey = skin_type_colors, legendPosition = "bottom", pointSize = 0.5) +
    scale_color_manual(labels = paste("<span style='color:", legend_labels$colors, "'>", 
                                      legend_labels$labels, "</span>"), 
                       values = skin_type_colors, guide = "none") +
    labs(title = title) +
    theme(axis.text = element_text(size = 14),
          axis.title = element_text(size = 14),
          legend.position = "bottom", legend.box = "horizontal", 
          legend.margin = margin(), legend.spacing.x = unit(1.0, 'pt'),
          legend.text = element_markdown(size = 14), legend.title = element_text(size = 14, vjust = 1),
          plot.margin = margin(t = fig_padding / 5, l = fig_padding / 5, 
                               r = fig_padding / 5, b = fig_padding / 5, unit = "pt")) +  
    guides(color = guide_legend(nrow = 6, override.aes = list(shape = NA), keywidth = unit(0, "pt")),
           shape = guide_legend(nrow = 3))
}

# Generate EASI and TLSS heatmaps
generate_EASI_TLSS_heatmaps <- function(metric, df_total, df_region, n_split = NULL) {
  
  #Relabel columns of total 
  colnames(df_total) <- gsub(
      paste0(metric, "_total"),
      "Visit", 
      colnames(df_total) 
    )

  # Make total heatmap
  total_hmap <- generate_heatmap(df_total, "Total", paste0(metric, " Total"))

  # Extract region names
  groups <- unique(stringr::str_extract(colnames(df_region), "_\\w+_"))
  groups <- gsub("_", "", groups)

  # Calculate clustering from all regions
  row_clusters <- dist(df_region)
  row_hclust <- hclust(row_clusters, method = "ward.D2")

  # Make a heatmap for each region
  region_hmap_list <- lapply(groups, function(x) {
    df <- df_region[, grepl(x, colnames(df_region))]

    #Remove the metric and group from the x-axis names
    colnames(df) <- gsub(
      paste0(metric, "_", x),
      "Visit", 
      colnames(df) 
    )

    generate_heatmap(df, stringr::str_to_title(x), x, 
      cluster_rows = as.dendrogram(row_hclust), 
      split_rows = n_split, show_heatmap_legend = FALSE)
  })

  # Combine Regions into single heatmap
  region_hmap <- Reduce("+", region_hmap_list)

  # Make Combined, total + region heatmap S
  combined_hmap <- region_hmap + total_hmap
  
  #Return
  out <- list("total" = total_hmap, "region" = region_hmap, "combined" = combined_hmap, "dend" = row_hclust)
}

# Make a plot of model diagnostics and effects for lmer and lme models 

plot_model_diagnostics <- function(model, model_label = "Model") {
  # Tidy fixed effects for forest plot
  tidy_df <- broom.mixed::tidy(model, effects = "fixed") %>%
    filter(term != "(Intercept)") %>%
    mutate(
      lower = estimate - 1.96 * std.error,
      upper = estimate + 1.96 * std.error,
      term = factor(term, levels = rev(unique(term)))
    )

  # Forest plot
  p_forest <- ggplot(tidy_df, aes(x = estimate, y = term)) +
    geom_pointrange(aes(xmin = lower, xmax = upper), color = "#0072B2") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
    labs(title = paste("Fixed Effects -", model_label),
         x = "Estimate (95% CI)", y = NULL) +
    theme_minimal(base_size = 12)

  # Residuals and fitted values
  df_diag <- data.frame(
    fitted = fitted(model, type = "pearson"),
    resid = residuals(model, type = "pearson"),
    std_resid = scale(resid(model, type = "pearson"))[,1]
  )

  # Residuals vs Fitted
  p1 <- ggplot(df_diag, aes(x = fitted, y = resid)) +
    geom_point(alpha = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(title = "Residuals vs Fitted", x = "Fitted", y = "Residuals") +
    theme_minimal()

  # Q-Q Plot
  p2 <- ggplot(df_diag, aes(sample = resid)) +
    stat_qq() +
    stat_qq_line() +
    labs(title = "Normal Q-Q Plot") +
    theme_minimal()

  # Scale-Location Plot
  p3 <- ggplot(df_diag, aes(x = fitted, y = sqrt(abs(std_resid)))) +
    geom_point(alpha = 0.6) +
    geom_smooth(method = "loess", se = FALSE, color = "red") +
    labs(title = "Scale-Location", y = "√|Standardized Residuals|") +
    theme_minimal()

  # Combine forest + stacked diagnostics
  p_forest + (p1 / p2 / p3) + plot_layout(widths = c(1.2, 2))
}