## ---------------------------------------
##
## Script name: 00_SummarizeAndPlot.R
##
## Purpose of script: 
##
## Author: Blaine Fritz
##
## Date Created: 2024-05-03
##
## Email: bgfritz@sund.ku.dk
##
## ---------------------------------------
##
## Notes:
##   
##
## ----------------------------------------

#Setup

rm(list = ls())

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

## -----------------------------------------

#Import Data 

rna <- read_delim(paste0(tab_dir, "01_rna_counts.csv")) %>% column_to_rownames("gene")
rna_pre <- read_delim(paste0(tab_dir, "01_rna_preprocessed.csv")) %>% column_to_rownames("gene")

micro <- import16S(taxa = "./generated_data/dada2/taxa-sp.RDS",
                   seqtab = "./generated_data/dada2/seqTab.nochimeras.RDS") #returns phylo object


micro_pre <- read_rds(paste0(tab_dir, "01_microbiome_preprocessed.rds"))

nmf <- read_delim(paste0(tab_dir, "01_nmf.csv")) %>% column_to_rownames("Study_ID") %>% drop_na()
nmf_pre <- read_delim(paste0(tab_dir, "01_nmf_preprocessed.csv"))  %>% column_to_rownames("Study_ID")

cyto <- read_delim(paste0(tab_dir, "01_cyto.csv")) %>% column_to_rownames("sample") %>% drop_na()
cyto_pre <- read_delim(paste0(tab_dir, "01_cyto_preprocessed.csv")) %>% column_to_rownames("sample") 


meta <- read_delim(paste0(tab_dir, "01_metadata_samples.csv"))

##------------------------------------------------------------------------------

# Summarize functions 

generate_RNAmicro_stats <- function(input, type = c("rna", "micro")) {
  if(type == "rna"){
    total_features <- nrow(input) # Total number of genes
    total_samples <- ncol(input) # Total number of samples
    total_counts <- colSums(input) # Total counts per sample
    average_counts <- mean(total_counts) # Average counts per sample
    min_counts <- min(total_counts) # Minimum counts per sample
    max_counts <- max(total_counts) # Maximum counts per sample
    median_counts <- median(total_counts) # Median counts per sample
  } else if(type=="micro"){
    
    total_samples <- nsamples(input) # Total number of samples
    total_features <-ntaxa(input) # Total number of OTUs (Operational Taxonomic Units)
    total_counts <- sample_sums(input) # Total counts per sample
    average_counts <- mean(total_counts)# Average counts per sample
    min_counts <- min(total_counts) # Minimum counts per sample
    max_counts <- max(total_counts) # Maximum counts per sample
    median_counts <- median(total_counts) # Median counts per sample
  }

  # Create a table
  statistics_table <- data.frame(
    Total_Samples = total_samples,
    Total_Features = total_features,
    #Total_Counts = sum(total_counts),
    Average_Counts = average_counts,
    Min_Counts = min_counts,
    Max_Counts = max_counts,
    Median_Counts = median_counts
  )
  
  return(statistics_table)
}

generate_cytoNMF_stats <- function(df){
  n_features <- ncol(df)
  n_samples <- nrow(df)
  
  statistics_table <- data.frame(
    Total_Samples = n_samples,
    Total_Features = n_features
  )
  
  return(statistics_table)
}

# Generate Summary Statistics - Data Preprocessing 

stats_rna <- 
  bind_rows("raw" = generate_RNAmicro_stats(rna, type = "rna"),
            "preprocessed" = generate_RNAmicro_stats(rna_pre, type = "rna"), .id = "method")

stats_micro <-
  bind_rows("raw" = generate_RNAmicro_stats(otu_table(micro, taxa_are_rows=F), type = "micro"),
            "preprocessed" = generate_RNAmicro_stats(otu_table(micro_pre,taxa_are_rows=F), type = "micro"),
            .id = "method")

stats_NMF <- 
  bind_rows("raw" = generate_cytoNMF_stats(nmf),
            "preprocessed" = generate_cytoNMF_stats(nmf_pre), 
            .id="method")

stats_cyto <- 
  bind_rows("raw" = generate_cytoNMF_stats(cyto),
            "preprocessed" = generate_cytoNMF_stats(cyto_pre), .id="method")


df_data_stats <- 
  bind_rows("rna" = stats_rna, 
            "micro" = stats_micro,
            "nmf" = stats_NMF,
            "cyto" = stats_cyto, .id="type")


write_csv(df_data_stats, paste0(tab_dir, "00_FilteringStats.csv"))

# PCA before and after filtering -----------------------------------------------

pca_rna <- lapply(list(rna, rna_pre), function(x){
  x <- as.matrix(x)
  df <- DESeq2::vst(x)
  df_pca <- prcomp(t(df))
})

pca_micro <- lapply(list(micro, micro_pre), function(x){
  x <- as.matrix(otu_table(x, taxa_are_rows=F))
  df <- compositions::clr(t(x))
  df_pca <- prcomp(t(df))
})

pca_nmf <- lapply(list(nmf, nmf_pre), function(x){
  x <- as.matrix(x) 
  df <- scale(x)
  df_pca <- prcomp(df)
})

pca_cyto <- lapply(list(cyto, cyto_pre), function(x){
  df <- scale(x)
  df_pca <- prcomp(df)
})


#-------------------------------------------------------------------------------

#Make plot of outliers and if they were removed


makeOutliermetadata <- function(df_raw, df_pre){
  outliers <- !colnames(df_raw) %in% colnames(df_pre)
  data.frame("sample" = colnames(df_raw), "filtered" = outliers)
}

#Make a list of the PCA plots for plotting 

plt_PCAs <- list(
  autoplot(pca_rna[[1]], data = makeOutliermetadata(rna, rna_pre), color= "filtered"),
  autoplot(pca_rna[[2]]),
  autoplot(pca_micro[[1]]),
  autoplot(pca_micro[[2]]),
  autoplot(pca_nmf[[1]], data = makeOutliermetadata(t(nmf), t(nmf_pre)), color= "filtered"),
  autoplot(pca_nmf[[2]]),
  autoplot(pca_cyto[[1]], data = makeOutliermetadata(t(cyto), t(cyto_pre)), color= "filtered"),
  autoplot(pca_cyto[[2]]))


plt_PCAs_format<-
lapply(plt_PCAs, function(x){
  
  x <- x + 
      scale_color_manual(values = c("black", "red")) + 
      theme(legend.position = "none")
  
  plt <- ggplot2::ggplotGrob(x)
  plt <- ggpubr::as_ggplot(plt)
  
  out <- plt + theme(legend.position = "none")
  
  return(out)
})


plt_PCAs_out<-
          plot_grid(plotlist = plt_PCAs_format, ncol = 2, labels = c("RNA", "",
                                                                     "16S", "", 
                                                                     "NMF", "",
                                                                     "CYTO", ""), vjust = c(1.5,0,
                                                                                            0,0,0,0,0))



ggsave(paste0(fig_dir, "00_SummaryPCA.png"), plt_PCAs_out, bg = "white", height = 8, width = 8)



