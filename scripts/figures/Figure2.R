#-----------------------------------------------------------------------------
# FIGURE 1: Microbiome Analyses
#-----------------------------------------------------------------------------
# Setup -----------------------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))
source(paste0(here::here(), "/scripts/figures/FigureFunctions.R"))
#------------------------------------------------------------------------------

# Define the function to make the figures 

generateMicrobiomeFigures <- function(micro_res_path){
  # Initialize output list
  results <- list()

  # Alpha Diversity Plots 
  df_alpha <- read_delim(file.path(micro_res_path, "df_alpha_diversity_inclmeta.csv"))
  meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv"))

  # Alpha Diversity Longitudinal ----------------------
  plt_alpha_longit <- df_alpha %>%
    filter(
      skin_type %in% c("LE", "NL")
    )  %>% 
    ggplot(aes(x=visit, y = Shannon, group = interaction(study_id, skin_type), 
      color = skin_type))+
      geom_line(alpha = 0.3)+
      geom_smooth(aes(group = skin_type))

  results$alpha_longit <- plt_alpha_longit

  # Alpha Diversity PCA - by Patient ------------------
  df_alpha_pca <- 
    df_alpha %>% 
      select(study_id, visit, skin_type, Shannon) %>% 
      filter(skin_type %in% c("LE", "NL")) %>% 
      mutate(
        category = paste0(visit, "_", skin_type)
      ) %>% 
      pivot_wider(id_cols = study_id, names_from = category, values_from = Shannon) %>% 
      na.omit()

  pca_alpha_pat <- prcomp(t(df_alpha_pca[,-1]))
  df_alpha_pca <- bind_cols(df_alpha_pca, data.frame(pca_alpha_pat$rotation))

  # Add TLSS group data 
  tlss_groups <- read_delim(file.path(tab_dir, "tlss", "df_tlss_response.csv"))
  df_alpha_pca <- left_join(df_alpha_pca, tlss_groups, by = "study_id")

  # Calculate variance explained
  var_explained <- pca_alpha_pat$sdev^2 / sum(pca_alpha_pat$sdev^2)
  pc1_var <- round(var_explained[1] * 100, 1)
  pc2_var <- round(var_explained[2] * 100, 1)

  #Make the plot 
  plt_alpha_pca <- 
    ggplot(df_alpha_pca, aes(x = PC1, y = PC2, color = flare_progression, label = study_id)) + 
      geom_text() + 
      labs(
        x = paste0("PC1 (", pc1_var, "%)"),
        y = paste0("PC2 (", pc2_var, "%)"),
        caption = "Excl. participants with NA"
      )

  results$alpha_pca_patient <- plt_alpha_pca

  # Alpha Diversity Longitudinal Subsetted----------------------

  plt_alpha_longit_sub <- df_alpha %>%
    filter(
      study_id %in% c("27", "33", "05", "07", "19", "04"),
      skin_type %in% c("LE", "NL")
    )  %>% 
    ggplot(aes(x=visit, y = Shannon, group = interaction(study_id, skin_type), 
      color = skin_type))+
      geom_line(alpha = 0.3)+
      geom_smooth(aes(group = skin_type))

  results$alpha_longit_sub <- plt_alpha_longit_sub

  # Plot Longituindal alpha by TLSS response 
  
  plt_alpha_longit_tlssgroups <- df_alpha %>%
    left_join(tlss_groups, by = "study_id") %>%
    filter(
      skin_type %in% c("LE", "NL")
    )  %>% 
    ggplot(aes(x=visit, y = Shannon, group = interaction(study_id, skin_type), 
      color = skin_type))+
      geom_line(alpha = 0.3)+
      geom_smooth(aes(group = skin_type))+
      facet_wrap(~flare_progression, nrow = 3, ncol = 1)

  results$alpha_longit_tlss_groups <- plt_alpha_longit_tlssgroups

  # Plot Alpha Regression Models -------------------------------
  models <- read_rds(file.path(micro_res_path, "analysis.rds"))

  # Initialize model list
  alpha_models <- list()

  #loop through the possible models and extract them 
  for (period in c("flare", "treatment")){
    for (model in c("base", "var")) {
      mod_name <- paste0("alpha_model_", period, "_", model)
      #extract each model
      alpha_models[[mod_name]] <- purrr::pluck(models, "alpha", "models", period, model, "model")          
    }
  }
  
  #plot model diags for each model to results
  for (name in names(alpha_models))
    results[[name]] <- plot_model_diagnostics(alpha_models[[name]])

  # Plot PCA of Beta diversity --------------------------------------------
  df_beta <- read_delim(file.path(micro_res_path, "df_beta_diversity.csv"))
  beta_kmeans <- read_delim(file.path(micro_res_path, "beta_kmeans.csv"))
  
  # Set up pca data
  pcoa_res <- ape::pcoa(df_beta[,-1])
  df_pcoa <- as.data.frame(pcoa_res$vectors)
  df_pcoa$sample <- df_beta$sample

  df_pcoa <- df_pcoa %>% 
    left_join(
      meta, by = "sample"
    ) %>%
    left_join(
      beta_kmeans, 
      by = "sample"
    ) %>% 
    left_join(
      tlss_groups, by = "study_id"
    )
  
  for (var in c("skin_type", "study_period", "cluster", "flare_progression")) {
    plt_name <- paste0("plt_pcoa_", var)

    results[[plt_name]] <- df_pcoa %>%
      ggplot(aes(x = Axis.1, y = Axis.2, color = factor(.data[[var]]))) + 
      geom_point()
  }

  # Plot Optimal Kmeans Clusters ------------------- 

  #within cluster sum of squares
  wss <- sapply(1:10, function(x){
    kmeans(pcoa_res$vectors[,1:2], centers = x, nstart = 10)$tot.withinss
  })

  df_elbow <- tibble(
    "clust" = factor(1:10), 
    "wss" = wss
  )

  plt_kmeans_elbow <- ggplot(data = df_elbow, aes(x = clust, y = wss, group = 1)) + 
    geom_point()+
    geom_line()

  results$plt_kmeans_elbow <- plt_kmeans_elbow

  # Plot Alluvial Plot 

  for (skin_type in c("LE", "NL")) {
    name <- paste0("plt_alluvial_", skin_type)

    plt_alluv <- 
      #Format data for plot 
      beta_kmeans %>% 
        left_join(meta, by = "sample")%>%
        filter(skin_type == !!skin_type) %>% 
        mutate(
          visit = factor(visit, levels = sort(unique(visit))), 
          cluster = factor(cluster)
        ) %>%
        # pipe into ggplot
        ggplot(aes(x = visit, stratum = cluster, alluvium = study_id, y = 1)) +
          ggalluvial::geom_flow(aes(fill = cluster), alpha = 0.8, curve_type = "xspline") +
          ggalluvial::geom_stratum(width = 0.2, fill = "gray", color = "black") +
          theme_minimal() +
          labs(title = file.path("Patient Cluster Transitions Over Time: ", skin_type),
               x = "Visit",
               y = "Patient ID",
               fill = "Cluster") +
          geom_vline(xintercept = 5.5, linetype = "dashed")+
          annotate("text", x = 6.1, y = 41, label = "Treatment Period", angle = 0, vjust = 0, size = 2.5) +
          theme(axis.text.y = element_blank(),
                axis.ticks.y = element_blank(),
                panel.grid.major.y = element_blank(),
                plot.title = element_text(hjust = 0.5))

  results[[name]] <- plt_alluv
  }

  return(results)
}

# Main ---------

microbiome_plots <- generateMicrobiomeFigures(file.path(tab_dir, "micro"))
microbiome_optimal_plots <- generateMicrobiomeFigures(file.path(tab_dir, "micro_optimal"))


plot_grid(plotlist = microbiome_plots[grep("pcoa", names(microbiome_plots))], ncol = 3)


plot_grid(
  microbiome_plots[["plt_beta_pcoa"]], 
  microbiome_optimal_plots[["plt_beta_pcoa"]],
  microbiome_plots[["plt_alluvial_LE"]],
  microbiome_optimal_plots[["plt_alluvial_LE"]], ncol = 2
)





