#------------------------------------------------------------------------------
# Perform Analysis on the RNA-seq data
#------------------------------------------------------------------------------

# Setup -----------------------------------------------------------------------
rm(list = ls()) #Clear the environment

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))
#------------------------------------------------------------------------------

# Import the RNA-seq data
rna <- read_delim(file.path(tab_dir, "01_rna_preprocessed.csv")) %>% 
  column_to_rownames("gene")

meta <- read_delim(file.path(tab_dir, "01_metadata_samples.csv")) %>%
    column_to_rownames("sample")

#Write a function to run the analysis 

analyzeRNAseq <- function(rna, meta, p_thresh = 0.05, lfc_thresh = 1.5, out_dir = NULL) {

  #Initialize list to store results 
  results <- list()

  # DEseq analysis -------------------------------------
  # Import metadata and set up DEseq object
  meta <- meta[colnames(rna),] %>% 
    filter(skin_type %in% c("LE", "NL")) %>% 
    mutate(type_visit = paste0(skin_type, "_", visit))

  # Set up DESeq object 
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = rna[,row.names(meta)],
    colData = meta, 
    design  = ~ study_id + type_visit) 

  #dds <- DESeq(dds)
  #Export and cache for troubleshooting
  #write_rds(dds, file.path("scratch/temp.rds"))
  dds <- read_rds("scratch/temp.rds")

  # Extract DE seq results for each visit

  res_LEvsNL <- list()

  for (visit in c("01", "03", "05", "06", "08", "10")) {
    #Extract the results
    dds_res <- results(dds, contrast = c("type_visit", 
        paste0("LE_", visit), 
        paste0("NL_", visit)))

    # Classify if up or down-regulated
    dds_res <- data.frame(dds_res) %>% 
      rownames_to_column("feature") %>% 
      mutate(
        dir = case_when(
          log2FoldChange > 0 ~ "UP", 
          log2FoldChange < 0 ~ "DOWN", 
          log2FoldChange == 0 ~ "NC")
      )
    # save to list  
    res_LEvsNL[[paste0("Visit_", visit)]] <- dds_res
  }

  # Filter by significant genes 

  res_LEvsNL_sig <- list()

  for(name in names(res_LEvsNL)){
    df <- res_LEvsNL[[name]]

    df <- df %>% 
      filter(padj < p_thresh & abs(log2FoldChange) > lfc_thresh)

    res_LEvsNL_sig[[name]] <- df
  }

  # Summarize the number of gene

  summary_df <- lapply(names(res_LEvsNL_sig), function(name) {
    df <- res_LEvsNL_sig[[name]]

    # Safely count stats
    n_processed <- nrow(rna)
    n_total_de <- nrow(df)
    n_up <- sum(df$dir == "UP", na.rm = TRUE)
    n_down <- sum(df$dir == "DOWN", na.rm = TRUE)
    n_nc <- sum(df$dir == "NC", na.rm = TRUE)

    data.frame(
      comparison = name,
      n_analyzed = n_processed,
      n_up = n_up,
      n_down = n_down,
      n_total = n_up + n_down,
      n_nc = n_nc
    )
  }) %>% bind_rows()

  results$df_summary <- summary_df

  # Collapse lists and store in results  
  results$res_LEvsNL <- res_LEvsNL %>% bind_rows(.id = "visit")
  results$res_LEvsNL_sig <- res_LEvsNL_sig %>% bind_rows(.id = "visit")

  # Identify and Characterize Longituindal Groups --------------------------------
 
  # binary matrix with -1 if significant and neg LFC and +1 if sig and positive LFC
  df <- results[["res_LEvsNL_sig"]] %>% 
    mutate(
      sig = case_when(
        dir == "DOWN" ~ -1, 
        dir == "UP" ~ 1
      )) %>% 
    pivot_wider( 
      id_cols = feature,
      names_from = visit, 
      values_from = sig, 
      values_fill = 0 
    )
  
  df_longit_features <- getLongitFeatures(df) 
  results$df_longit_features <- df_longit_features

  #-------------------------------------------------------------------------------
  # Perform GO enrichment on the longituindal groups -----------------------------
  #-------------------------------------------------------------------------------

  # Get databases for enrichment and background genes
  db_go <- getMsigDB(collection = "C5", subcollections = "GO:BP") # GO Biological Processes
  bg_genes <- rownames(rna)
  pathways <- unique(db_go$gs_name)

  # merge both treat and flare goups 
  df_longit_features <- df_longit_features %>% 
    pivot_longer(cols = c("flare_group", "treat_group"), values_to = "longit_group_name")

  #get unique group names
  all_groups <- unique(df_longit_features$longit_group_name)

  #run enrichment on each group
  results_enrich <- lapply(all_groups, function(group){
    print(paste0("Running Enrichment on: ", group))
    genes_of_interest <- df_longit_features %>% filter(longit_group_name == group) %>% pull(feature)
    enrich <- msigdb_enrichment(db_go, pathways, bg_genes, genes_of_interest)

    if (length(enrich) == 0) {
      return(NULL)  # If no enriched pathways, return NULL
    }

    enrich <- do.call(rbind.data.frame, enrich)
    enrich$group <- group
    
    return(enrich)
  })

  names(results_enrich) <- all_groups

  results$res_enrich <- 
    tibble(bind_rows(results_enrich, .id = "group_name"))
  

  #export the results 
  if (!is.null(out_dir)) {
    if (!dir.exists(out_dir)) {
      dir.create(out_dir)
    }

    #Export the results
    write_csv(results[["res_enrich"]], file.path(out_dir, "enrichment_results.csv"))
    write_csv(as.data.frame(counts(dds, normalized = TRUE)), file.path(out_dir, "rna_normalized.csv"))
    write_csv(results[["res_LEvsNL"]], file.path(out_dir, "DESeq_LEvsNL_all.csv"))
    write_csv(results[["res_LEvsNL_sig"]], file.path(out_dir, "DESeq_LEvsNL_sig.csv"))
    write_csv(results[["df_summary"]], file.path(out_dir, "DESeq_summary.csv"))
    write_csv(results[["df_longit_features"]], file.path(out_dir, "df_longit_features.csv"))
    write_rds(dds, file.path(out_dir, "DESeq_LEvsNL.rds"))

  }
  return(results)
}


rna_results <- analyzeRNAseq(rna, meta, lfc_thresh = 1, out_dir = file.path(tab_dir, "rna_seq"))

