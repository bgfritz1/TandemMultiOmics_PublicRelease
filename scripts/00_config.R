## ---------------------------------------
##
## Script name: 00_Config.R
##
## Purpose of script: 
## Config file to setup themes, paths, parameters, etc. 
## 
## Author: Blaine Fritz
##
## Date Created: 2023-12-01
## Email: bgfritz@sund.ku.dk
##
##  ----------------------------------------------------------------------------
##
## Notes: Inspired from https://github.com/jgrembi/capscan-profiling-human-intestine/blob/4c470b3d3a8e28db10fcc1926305a5a44dfb011f/0-config.R
##   
##
##  ----------------------------------------------------------------------------

rm(list=ls())

#libraries
library(tidyverse)
library(ggtext)
library(ggbeeswarm)
library(phyloseq)
library(gridExtra)
library(ggpubr)
library(cowplot)
library(PCAtools)
library(ComplexHeatmap)
library(compositions)
library(vegan)
library(circlize)
library(scico)
library(cowplot)

#--------------------------------------------
# Specify Directories
#--------------------------------------------

out_dir = paste0(here::here(), "/results/")

fig_dir = paste0(out_dir, "generated_figures/")
tab_dir = paste0(out_dir, "generated_tables/")
rds_dir = paste0(out_dir, "generated_rds/")

meta_sample_path = paste0(tab_dir, "01_meta_samples.csv")


#------------------------------------------------
# Check that output dirs exist and create if not
#------------------------------------------------

for(dir in file.path(c(out_dir, fig_dir, tab_dir, rds_dir))){
  if (!dir.exists(dir)) {dir.create(dir, recursive = T)}
}

#--------------------------------------------
# Set seed
#--------------------------------------------
project_seed <- 100

#--------------------------------------------
# Prefiltering Parameters 
#--------------------------------------------

#16S:
microbiome_smallest_group <- 20 
microbiome_minObservations <- 5
micobiome_summarylevel <- "Genus"

#RNA
rna_smallest_group <- 12 
rna_minObservations <- 10
rna_minCounts <- 20000000
rna_filterXY <- T


#--------------------------------------------
# Set white theme for all figures
#--------------------------------------------

theme_set(theme_minimal()+
            theme(
              panel.background = element_rect(fill = "transparent", colour = NA), # bg of the panel
              plot.background = element_rect(fill = "transparent", colour = NA), # get rid of legend bg
              legend.background = element_rect(fill = "transparent", colour = NA), 
              legend.key = element_rect(fill = "transparent", color = NA),
              legend.text=element_markdown(size=14),
              legend.title = element_text(size = 14),
              axis.text = element_text(size = 14),
              axis.title = element_text(size = 14),
              strip.text = element_text(size = 14)))

fig_padding = 15

#--------------------------------------------
# Set colors for Skin types 
#--------------------------------------------

# Skin Type 
SkinTypeCols <- c("SK" = '#5fc000',"NS" = '#842cc0', "NL" = '#13c0be',"LE" = '#d01816')
SkinTypeLabels <- c("SK"= "Healthy Control", "NS" = "Nasal Swab", "NL" = "Non-lesional AD", "LE" = "Lesional AD")

# Visit 
VisitLabels <- c("01","02","03","04","05","06","07", "08", "09", "10")
VisitCol_fun <- circlize::colorRamp2(c(1, 5, 10), scico::scico(3,palette="managua"))
VisitCols <- VisitCol_fun(seq(1,10))
names(VisitCols) <- VisitLabels

#TLSS scale 
TLSSCol_fun <- circlize::colorRamp2(c(0, 12), scico::scico(2,palette="buda"))
TLSS_cols <- TLSSCol_fun(seq(1,12))
names(TLSS_cols) <- paste0(seq(1,12))


#Store these in a vector c("var_name" = Color Palette)
colors <- list("skin_type" = c(SkinTypeCols), 
               "visit" = c(VisitCols))

#--------------------------------------------
# Helper Functions
#--------------------------------------------


## Load Required Functions 

importCytokine <- function(path, excel_sheet_name){
  require(readxl)
  
  targets <- c("IL-18",
               "IL-22" ,
               "IL-31" ,
               "IL-33" ,
               "IL-8"  ,
               "IP-10" ,
               "MDC"   , 
               "MIP-3α",
               "TARC"  ,
               "VEGF-A",
               "IL-1α" ,
               "IL-1RA")
  
  ugly_data <- read_excel(path, sheet = excel_sheet_name)
  #Extract protein concentration data 
  protein_data <- ugly_data[-1,c(1,2,3,5)]
  colnames(protein_data) <- c("sample", "Plates", "Protein_Plate_#", 
                              "Concentration_protein_µg/mL")
  # For each target, get that column and the following two
  data_split<-
    lapply(targets, function(x){
      index <- grep(x, colnames(ugly_data)) 
      data <- ugly_data[, c(index, index+1, index+2)] 
      colnames(data) <- c("Conc_pg/mL", "Range", "Conc_ProteinCorrected_pg/µg")
      data <- data[-1,]
      #join protein data
      data <- bind_cols(protein_data, data)
      return(data)
    })
  #Set names for the list 
  names(data_split) <- targets
  #Bind rows into single data frame
  data_tidy <- bind_rows(data_split, .id = "target")
  return(data_tidy)
}

importMetadata <- function(path_ad, path_ctl) {
  
  meta_ad <- 
    read_delim(path_ad, col_types = cols(.default = "c")) %>%
    filter(redcap_event_name != "study_completion_arm_1") %>%
    separate_wider_regex(redcap_event_name, 
                         patterns = c("visit_",
                                      visit = "[0-9]+",
                                      "_.*")) %>% 
    mutate(across(c(study_id, visit), ~str_pad(.x, side = "left", pad = 0, width = 2))) %>%
    mutate(record_id = paste0("TM-", 
                              study_id,
                              "-",
                              visit)) %>%
    relocate(c(visit, record_id), .after = "study_id") 
  
  meta_ctl <- 
    read_delim(path_ctl, col_types = cols(.default = "c"))  %>%
    mutate(record_id = paste0("TM-", str_extract(record_id, "[0-9]{2}"), "R-01")) %>% 
    mutate(study_id = str_pad(study_id, side = "left", pad = 0, width = 2))
  
  meta_clean <- bind_rows(meta_ad, meta_ctl)

  
  return(meta_clean)
}

standardizeRNAnames <- function(rna_names, rna_key) {
  
  key <- 
    rna_key %>% 
    separate_wider_delim(sample_id, 
                         names = c("study_ID", "patient_id", "visit","sample_type",
                                   "skin_type"),
                         delim = "-") %>%
    mutate(clean_id = c(paste("TM",
                              patient_id,
                              visit,
                              "RNA", 
                              skin_type, sep = "-")))
  
  lookup <- toupper(key$clean_id)
  names(lookup) <- key$rna_seq_id
  
  if(any(duplicated(lookup))){
    dups <- lookup[duplicated(lookup)]
    warning("WARNING: Names contain duplicates, when they should
                   probably be unique:\n", paste0(dups, "\n"))
  }
  
  return(unname(lookup[rna_names]))
  
}

standardize16SNames <- function(names){
  key <- 
    data.frame("old" = toupper(names)) %>%
    separate_wider_regex(old, 
                         patterns = c(study_id = "TM", 
                                      patient_id = "[0-9]{2}R?",
                                      visit = "[0-9]{2}",
                                      sample_type = "S",
                                      skin_type = ".*")) %>%
    #Change Nasal Swab from NA to NS to avoid confusion with missing values (NA)
    mutate(skin_type = case_when(skin_type == "NA" ~ "NS", .default = skin_type)) %>%
    mutate(new = toupper(paste(study_id, 
                               patient_id, 
                               visit, 
                               "16S", 
                               skin_type, 
                               sep = "-")))
  
  if(any(duplicated(key$new))){
    dups <- key$new[duplicated(key$new)]
    warning("WARNING: Names contain duplicates, when they should
                   probably be unique:\n", paste0(dups, "\n"))
  }
  
  return(key$new)
}

remove_low_variance <- function(data, threshold, scale = FALSE) {
  # Calculate variance of each row
  row_var <- apply(data, 1, var)
  
  # Find rows with variance below threshold
  low_variance_rows <- which(row_var < threshold)
  
  # Remove rows with low variance
  filtered_data <- data[-low_variance_rows, ]
  
  return(filtered_data)
}

standardizeCytokineNMFnames <- function(sample_names, analysis) {
  key <- 
    data.frame("old" = toupper(sample_names)) %>%
    separate_wider_regex(old, pattern = c(study_id = "TM", "_|-",
                                          patient_id = "[0-9]+R?","_|-",
                                          visit = "[0-9]+", "_|-",
                                          type = "T+L?N?" , "_|-",
                                          tape_nr = ".*")) %>%
    mutate(skin_type = case_when(type == "TL" ~ "LE",
                                 type == "TN" ~ "NL",
                                 type == "T" ~ "SK",
                                 .default = type)) %>%
    mutate(new = paste(study_id, patient_id, visit, analysis, skin_type, sep = "-"))
  
  return(key$new)
}

getSampleID <- function(record_id, type, skin_type){
  vals <- c("biops" = "RNA", "swab" = "16S", "tape" = "CYTOKINE")
  out <- paste0(record_id,"-", vals[type],"-", skin_type)
  return(out)
}

checkOutputDir <- function(){
  out_dir <- "./results"
  
  if (!dir.exists(out_dir)) {dir.create(out_dir)}
  
  dirs <- c("generated_data", 
            "generated_figures",
            "generated_rds") 
  
  for(dir in file.path(out_dir, dirs)){
    if (!dir.exists(dir)) {dir.create(dir, recursive = T)}
  }
}

getMetadata <- function(sample_ids){
  # This function takes a data set and a vector of sample id's
  # probably col or row numbers and returns a list with the matching 
  # metadata for the samples 
  
  meta_samples <- read_delim(here::here(meta_sample_path))
  
  if(all(sample_ids %in% meta_samples$sample)){
    print("All samples IDs found")
    if(any(duplicated(meta_samples))){
      dups <- meta_samples$sample[duplicated(meta_samples$sample)]
      warning("WARNING: The following metadata lines are duplicated:\n", 
              paste0(dups, "\n"),
              "These will be collapsed.")
      meta_samples <- meta_samples %>% distinct()
    }
  } else {
    missing_metadata <- sample_ids[!(sample_ids %in% meta_samples$sample)]
    warning("WARNING: The following samples are missing metadata:\n", 
            paste0(missing_metadata, "\n"))
  }
  
  meta_out <- 
    data.frame("sample" = sample_ids)  %>%
    left_join(meta_samples, by = c("sample")) %>%
    
    return(list("data" = df_data, "metadata" = meta_out[]))
}

detect_outliers <- function(pca_obj, threshold = 2) {
  # Get the scores of the first two principal components
  pc_scores <- pca_obj$rotated[, c("PC1","PC2")]
  
  # Calculate the mean and standard deviation of PC1 and PC2
  pc_mean <- apply(pc_scores, 2, mean)
  pc_sd <- apply(pc_scores, 2, sd)
  
  # Calculate the Mahalanobis distance for each data point
  mahalanobis_dist <- mahalanobis(pc_scores, center = pc_mean, cov = diag(pc_sd))
  print(max(mahalanobis_dist))
  # Determine outliers based on the threshold
  outliers <- which(mahalanobis_dist > threshold)
  
  return(names(outliers))
}

makePCA <- function(data, metadata, shape_var=NULL, col_var=NULL, col_scale=NULL, labs=NULL, lab_outliers=F, out_thresh=2){
  #Samples should be columns and variables in rows
  
  df_pca <- pca(data, metadata)
  
  if(lab_outliers){
    outliers <- detect_outliers(df_pca, threshold = out_thresh)
    labs <- ifelse(colnames(data) %in% outliers, colnames(data), "")
  }
  
  
  biplot(df_pca, colby = col_var, shape = shape_var,
         colkey = col_scale, legendPosition = "bottom", pointSize = 2, lab = labs, max.overlaps = Inf)+
    # scale_color_manual(values = col_scale, 
    #                    guide = "none") +
    theme(axis.text = element_text(size = 14),
          axis.title = element_text(size = 14),
          axis.title.y = element_textbox_simple(
            hjust = 0.5,
            orientation = "left-rotated",
            minwidth = unit(1, "in"),
            maxwidth = unit(4, "in"),
            padding = margin(4, 4, 2, 4),
            margin = margin(0, 0, 2, 0)),
          legend.position = "right",
          legend.box = "horizontal",
          legend.margin = margin(),
          legend.spacing.x = unit(1.0, 'pt'),
          ## This line is needed with the above (lines 205-211) to change the color of the legend text to match the points
          legend.text=element_markdown(size=14),
          legend.title = element_text(size = 14, vjust = 1),
          plot.margin = margin(t = fig_padding/5, l = fig_padding/5, r = fig_padding/5, b = fig_padding/5, unit = "pt")) + 
    guides(color = guide_legend(nrow = 10, ncol = 1,
                                #override.aes = list(shape = NA),
                                keywidth = unit(4, "pt"), byrow = T, title.position = "top"),
           shape = guide_legend(nrow = 3))
  
}

makeHeatmap <- function(data, metadata = NULL, name, main, col_km = NULL, annot = "column") {
  mat <- as.matrix(data)
  
  # Set row and column names
  rownames(mat) <- NULL
  colnames(mat) <- NULL
  
  # Define color palette
  col_fun <- circlize::colorRamp2(seq(min(mat) - 0.1 * min(mat), max(mat) + 0.1 * max(mat), length.out = 20),
                                  scico::scico(20, palette = "vik"))
  
  
  # Heatmap with or without metadata
  ha = NULL 
  
#Make annotation if metadata present
  if (!is.null(metadata)){
  
    ha <- HeatmapAnnotation(
      "Skin Type" = metadata$skin_type, 
      "Visit" = metadata$visit,
      "TLSS" = metadata$total_tlss,
      col = list(
        "Skin Type" = SkinTypeCols,
        "Visit" = VisitCols,
        "TLSS" = TLSSCol_fun
      ),
      which=annot
    )
  }
  
  if(annot=="column"){
    ht = Heatmap(
      mat, 
      top_annotation = ha, 
      column_dend_height = unit(4, "cm"),
      col = col_fun, 
      name = name,
      column_title = main,
      column_km = col_km)
    
  } else if (annot=="row"){
    ht = Heatmap(
      mat, 
      left_annotation = ha,
      column_dend_height = unit(4, "cm"),
      col = col_fun, 
      name = name,
      column_title = main,
      column_km = col_km
    )
  }
  return(ht)
}

makePCAvars <- function(data, vars, lab_out=F, out_thresh=2){
  out<-
  lapply(vars, function(x){
    if(x=="total_tlss"){
      makePCA(data, 
              getMetadata(colnames(data)) %>% column_to_rownames("sample"),
              col_var = x,
              lab_outliers = lab_out,
              out_thresh = out_thresh)+
        scale_colour_gradient(low = TLSSCol_fun(1), high = TLSSCol_fun(12), na.value = "transparent")
    }
    else{
      makePCA(data, 
              getMetadata(colnames(data)) %>% column_to_rownames("sample"),
              col_var = x,
              col_scale = colors[[x]],
              lab_outliers = lab_out,
              out_thresh = out_thresh)
      
    }

  })
  names(out) <- vars
  return(out)
}

makePCAHeatmaps <- function(pcas, heatmap, name){
  
  lay <- rbind(c(1,1,2,2,3,3),
               c(4,4,4,4,4,4),
               c(4,4,4,4,4,4))
  
  margin <- theme(plot.margin = unit(c(0.5,0.5,0.5,0.5), "cm"))
  
  g <- list(pcas[[1]], 
            pcas[[2]], 
            pcas[[3]],
            as_ggplot(grid.grabExpr(ComplexHeatmap::draw(heatmap), wrap = TRUE, warn = FALSE)) 
            )
  
  #p.final <- arrangeGrob(grobs=lapply(g,"+",margin), layout_matrix = lay)
  p.final <- arrangeGrob(grobs=g, layout_matrix = lay)
  p <- as_ggplot(p.final) #+ # transform to a ggplot
  #  draw_plot_label(label = c("a", "b", "c"), size = 32, x = c(0, 0.48, 0), y = c(1,1,0.5)))
  return(p)
}

getEnsemblGenes <- function(filters = c("transcript_biotype","chromosome_name"), values = list("protein_coding",c(1:22))) {
  
  require(biomaRt)
  mart <- useMart(biomart = "ENSEMBL_MART_ENSEMBL", 
                  dataset = "hsapiens_gene_ensembl", 
                  host = 'https://www.ensembl.org')
  genes <- biomaRt::getBM(attributes = c("ensembl_gene_id",
                                         "external_gene_name",
                                         "chromosome_name",
                                         "transcript_biotype"),
                          filters = filters,
                          values = values,
                          mart = mart)
  
  return(genes)
  
}

getHighVarFeat <- function(df, margin, n_top=200){
  rowvars <- apply(df, margin, var)
  select <- order(rowvars, decreasing = TRUE)[seq_len(min(n_top, length(rowvars)))]
  if(margin==1)
  return(df[select,])
}

calcNorm <- function(data, data_type, remove_low_var=F, var_thresh=NULL){
  #Input should be matrix with samples as columns and features as rows
  if(data_type=="rna"){
    df <- DESeq2::varianceStabilizingTransformation(as.matrix(data))
  }
  else if (data_type =="16S") {
    df<-clr(data)
    df<-as.matrix(df)
  }
  else if (data_type %in% c("nmf", "cyto")){
    df <- as.matrix(data)
    df <- t(scale(t(df)))
  }
  if(isTRUE(remove_low_var)){
    df <- remove_low_variance(df, var_thresh)
  }
  return(df)
}

#Maybe don't need this function????
calcDistances <- function(data, data_type){
  if(data_type=="rna"){
    ord <- vegan::vegdist(t(data), method = "bray")
    #ord <- lsa::cosine(data)
  } else if (data_type =="16S") {
    ord <- vegan::vegdist(data, method = "robust.aitchison")
    #ord <- lsa::cosine(data)
  } else if (data_type %in% c("nmf", "cyto")){
    ord <- vegan::vegdist(t(data), method = "euclidean", na.rm = T) 
    #ord <- lsa::cosine(data)
  }
  else {
    stop("Haven't implemented this yet or might be wrong entry")
  }
  return(as.matrix(ord))
}

# Define a function to calculate mean of each feature across all patients for each day
calculate_daily_means <- function(data) {
  # Extract day from sample names
  sample_names <- colnames(data)
  day <- paste0("Day_", gsub(".*_(\\d+)_.*", "\\1", sample_names))
  
  # Create a dataframe to store the results
  result <- data.frame(row.names = rownames(data))
  
  # Calculate mean for each day and feature
  for (i in 1:length(unique(day))) {
    current_day <- unique(day)[i]
    current_samples <- sample_names[day == current_day]
    result[, as.character(current_day)] <- rowMeans(data[, current_samples, drop = FALSE])
  }
  
  #order colnames
  result <- result[,order(colnames(result))]
  
  return(result[,order(colnames(result))])
}

#Find Complete Cases 

findCompleteCases <- function(samples, methods, skin_types, time_points){
  
  complete_cases <- character(0) #Initialize output vector
  
  for(patient_id in unique(sub("TM-(\\d+R*)-.*", "\\1", samples))){
    patient_samples <- character(0)
    print(paste0(patient_id, "-------------------------------------"))
    for (time_point in time_points){
      #for each time point, get all samples
      pat_samples <- grep(paste0("TM-",patient_id, "-", 
                                 time_point, "-(",
                                 paste(methods, collapse="|"), ")-(",
                                 paste(skin_types, collapse="|"), ")"),
                          samples, value = T)
      #add to total patient samples
      print(paste0("found: ", length(pat_samples), " patient samples"))
      patient_samples <- c(patient_samples, pat_samples)
    }
    
    print(paste0("looking for ", length(time_points) * length(methods) * length(skin_types), " samples"))
    print(paste0("Found: ", length(patient_samples), " samples"))
    if(length(patient_samples) == length(time_points) * length(methods) * length(skin_types)){
      print("Cases complete")
      complete_cases <- c(complete_cases, patient_samples)
    } else {print("Cases Not complete")}
  }
  return(complete_cases)
}

fixNames <- function(sample_names, sep="-", replace = "_", remove_condition=F, remove_method=F){
  names <- gsub(sep, replace, sample_names)
  
  if(isTRUE(remove_method)){
    names <- gsub(paste0("(RNA|CYTO|NMF|16S)", sep), "", names)
  }
  
  if(isTRUE(remove_condition)){
    names <- gsub(paste0(replace,"(LE|NL|SK).*"), "", names)
  }
  return(names)
}

importData <- function(path, data_type){
  if(data_type == "rna"){
    df <- read_delim(path) %>% column_to_rownames("gene")
  }
  if(data_type == "microbiome") {
    df <- read_rds(path)
    df <- t(phyloseq::otu_table(df))
  }
  
  if(data_type == "nmf"){
    df <- read_delim(path) %>% 
      filter(!duplicated(Study_ID)) %>%
      column_to_rownames("Study_ID") %>% 
      filter(!if_any(everything(), is.na)) %>%
      t()
  }
  if(data_type == "cyto"){
    df <- read_delim(path) %>%
      column_to_rownames("sample") %>%
      filter(!if_any(everything(), is.na)) %>%
      t()
  } 
  if(data_type == "metadata"){
    read_delim(path)
  }
  return(data.frame(df))
}

NormalizeAndScale <- function(data, data_type, remove_low_var=F, var_thresh=NULL, scale_rna_microbiome_features=F){
  #Input should be matrix with samples as columns and features as rows
  if(data_type=="rna"){
    df <- DESeq2::varianceStabilizingTransformation(as.matrix(data))
  }
  else if (data_type =="microbiome") {
    df<-clr(data)
    df<-as.matrix(df)
  }
  else if (data_type %in% c("nmf", "cyto")){
    df <- as.matrix(data)
    df <- t(scale(t(df)))
  }
  if(data_type %in% c("rna", "microbiome") & isTRUE(remove_low_var)){
    df <-remove_low_variance(df, var_thresh)
  }
  if(isTRUE(scale_rna_microbiome_features) & data_type %in% c("rna", "microbiome")){
    df <- t(df) %>% scale() %>% t()
  }
  return(df)
}

runFeatureKmeans <- function(df, conditions = NULL, n_clust, collapse_day=F, order_by_day=F, seed=1){
  
  # Test each condition seperately if multiple conditions
  if(length(conditions)>0){
  
    df_list <-lapply(seq_along(conditions), function(x){
      df_cond <-df[,grepl(conditions[x], colnames(df))]
      
      if(isTRUE(collapse_day)){
        df_cond <- calculate_daily_means(df_cond)
      }
      
      if(isTRUE(order_by_day)){
        df_cond <- orderSamplesbyDay(df_cond)
      }
      set.seed(seed)
      k_res <- kmeans(df_cond, centers=n_clust)
      k_clusters <- data.frame(feature = k_res$cluster %>% names,
                               cluster = k_res$cluster %>% as.factor, row.names = NULL) %>%
        left_join(data.frame(df_cond) %>% rownames_to_column("feature"), by = "feature")
      
      if(!isTRUE(collapse_day)){
        colnames(k_clusters) <- fixNames(colnames(k_clusters), sep = "_", remove_condition = T)
      }
     
      return(k_clusters)
      
    })
    
    names(df_list) <- conditions
    out <- bind_rows(df_list, .id = "condition")
    
  }
  
  if(is.null(conditions)){
    
    if(isTRUE(collapse_day)){
      df <- calculate_daily_means(df)
    }
    
    if(isTRUE(order_by_day)){
      df <- orderSamplesbyDay(df)
    }

    set.seed(seed)
    k_res <- kmeans(df, centers=n_clust)
    k_clusters <- data.frame(feature = k_res$cluster %>% names,
                             cluster = k_res$cluster %>% as.factor, row.names = NULL) %>%
      left_join(data.frame(df) %>% rownames_to_column("feature"), by = "feature")
   
    if(!isTRUE(collapse_day)){
      colnames(k_clusters) <- fixNames(colnames(k_clusters), sep = "_", remove_condition = T)
    }
    
    out <- k_clusters

  }
  return(out)
}

combineAllData <- function(list, n_clust, remove_NS=T, complete_cases=F){
  
  #Fix column names and order
  df_list = lapply(data_list, function(x){
    colnames(x) <- fixNames(colnames(x), "_", "_", remove_condition = F, remove_method = T) #dont need to fix delimiters, just remove analysis type
    df_formatted <- data.frame(x[,order(colnames(x))]) %>% rownames_to_column("feature")
    return(df_formatted)
    
  })
  
  df_combined = bind_rows(df_list)
  
  if(isTRUE(remove_NS)){
    df_combined = df_combined[,!grepl("NS", colnames(df_combined))]
  }
  
  if(isTRUE(complete_cases)){
    na_columns = which(colSums(is.na(df_combined)) > 0)
    df_combined = df_combined[,-na_columns]
  }
  
  return(data.frame(df_combined) %>% column_to_rownames("feature"))
}

orderSamplesbyDay <- function(df){
  #Note: Doesn't account for sample type (LE/NL/NS)
  samples <- colnames(df)
  sample_day <- sub("([^_]+_){2}([^_]+)_.*", "\\2", samples)
  
  return(df[,samples[order(sample_day)]])
}

plotKmeansDay <- function(df){
  plt_data <- df %>% pivot_longer(starts_with("Day"),
                                  names_to = "Day",
                                  values_to = "norm_expression")
  
  ggplot(plt_data, aes(x=Day, y = norm_expression))+
    geom_line(alpha = 0.01, linewidth = 0.1, aes(group=feature))+
    geom_boxplot(width = 0.2, outlier.shape=NA, alpha = 0.9)
}

plotKmeansChrono <- function(df){
  plt_data <- df %>% pivot_longer(starts_with("TM"),
                                  names_to = "Sample",
                                  values_to = "norm_expression")
  
  ggplot(plt_data, aes(x=Sample, y = norm_expression))+
    geom_boxplot(width = 0.2, outlier.shape=NA, alpha = 0.9)
}
