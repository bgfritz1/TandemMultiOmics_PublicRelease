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

  cat("[INFO] Starting RNA-seq analysis...\n")
  
  #Initialize list to store results 
  results <- list()

  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  # DEseq analysis -------------------------------------
  cat("[INFO] Importing RNA-seq and metadata...\n")
  # Import metadata and set up DEseq object
  meta <- meta[colnames(rna),] %>% 
    filter(skin_type %in% c("LE", "NL")) %>% 
    mutate(type_visit = paste0(skin_type, "_", visit))

  # Set up DESeq object 
  cat("[INFO] Setting up DESeq object and importing metadata...\n")
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = rna[,row.names(meta)],
    colData = meta, 
    design  = ~ study_id + type_visit)  

  library("BiocParallel")
  register(SnowParam(6))

  dds <- DESeq(dds, parallel = TRUE)
  #Export and cache for troubleshooting
  #write_rds(dds, file.path(tab_dir, "rna_seq", "DESeq_LEvsNL.rds"))
  #dds <- read_rds(file.path(tab_dir, "rna_seq", "DESeq_LEvsNL.rds"))

  # Extract DE seq results for each visit

  res_LEvsNL <- list()

  for (visit in c("01", "03", "05", "06", "08", "10")) {
    cat(paste0("[INFO] Extracting DESeq results for each visit ", visit, "...\n"))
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

  cat("[INFO] Filtering significant genes...\n")
  # Filter by significant genes 

  res_LEvsNL_sig <- list()

  for(name in names(res_LEvsNL)){
    df <- res_LEvsNL[[name]]

    df <- df %>% 
      filter(padj < p_thresh & abs(log2FoldChange) > lfc_thresh)

    res_LEvsNL_sig[[name]] <- df
  }

  cat("[INFO] Summarizing DESeq results...\n")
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

  # Get the vst transformed counts for later 
  vst_mat <- assay(vst(dds, blind = TRUE))
  results$rna_vst <- as.data.frame(vst_mat)


  # Collapse lists and store in results  
  results$res_LEvsNL <- res_LEvsNL %>% bind_rows(.id = "visit")
  results$res_LEvsNL_sig <- res_LEvsNL_sig %>% bind_rows(.id = "visit")

  cat("[INFO] Identifying and characterizing longitudinal groups...\n")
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

  cat("[INFO] Performing GO enrichment on longitudinal groups...\n")
  #-------------------------------------------------------------------------------
  # Perform GO enrichment on the longituindal groups -----------------------------
  #-------------------------------------------------------------------------------
  cat("[INFO] Running Enrichment...\n")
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
  
  cat("[INFO] Exporting results to output directory...\n")
  #export the results 
  if (!is.null(out_dir)) {
    if (!dir.exists(out_dir)) {
      dir.create(out_dir, recursive = TRUE)
    }

    #Export the results
    write_csv(results[["res_enrich"]], file.path(out_dir, "enrichment_results.csv"))
    write_csv(results[["rna_vst"]] %>% rownames_to_column("gene"), file.path(out_dir, "rna_normalized.csv"))
    write_csv(results[["res_LEvsNL"]], file.path(out_dir, "DESeq_LEvsNL_all.csv"))
    write_csv(results[["res_LEvsNL_sig"]], file.path(out_dir, "DESeq_LEvsNL_sig.csv"))
    write_csv(results[["df_summary"]], file.path(out_dir, "DESeq_summary.csv"))
    write_csv(results[["df_longit_features"]], file.path(out_dir, "df_longit_features.csv"))
    write_rds(dds, file.path(out_dir, "DESeq_LEvsNL.rds"))

  }
  cat("[INFO] RNA-seq analysis complete.\n")
  return(results)
}

analyze_ASV_DE <- function(rna, meta, asv_data, asv_list, asv_threshold = 0.2, tlss_threshold = 4) {
  # Standardize sample names in 16S data to match RNAseq sample names
  asv_data <- asv_data %>%
    mutate(sample = str_replace(sample, "_16S_", "_RNA_")) %>%  # Replace "_16S_" with "_RNA_"
    filter(sample %in% colnames(rna))  # Exclude 16S samples without matching RNA samples

  # Filter for relevant ASVs and classify abundance groups
  asv_data <- asv_data %>%
    select(sample, all_of(asv_list)) %>%
    pivot_longer(cols = -sample, names_to = "asv", values_to = "abundance") %>%
    mutate(asv_group = ifelse(abundance > asv_threshold, "high", "low"))

  # Merge ASV data with metadata
  meta <- meta %>%
    rownames_to_column("sample") %>%
    filter(sample %in% asv_data$sample) %>%  # Ensure metadata matches filtered ASV samples
    filter(!is.na(total_tlss)) %>%  # Exclude samples with missing TLSS scores
    left_join(asv_data, by = "sample") %>%
    mutate(
      tlss_group = ifelse(total_tlss > tlss_threshold, "high_tlss", "low_tlss")
    ) %>%
    filter(skin_type == "LE")  # Focus on LE skin

  # Run DESeq2 analysis for each ASV and TLSS group
  results <- lapply(unique(meta$asv), function(asv) {
    lapply(unique(meta$tlss_group), function(tlss) {
      dds <- DESeq2::DESeqDataSetFromMatrix(
        countData = rna[, meta$sample[meta$asv == asv & meta$tlss_group == tlss]],
        colData = meta[meta$asv == asv & meta$tlss_group == tlss, ],
        design = ~ asv_group
      )
      dds <- DESeq2::DESeq(dds)
      res <- DESeq2::results(dds, contrast = c("asv_group", "high", "low"))
      res <- as.data.frame(res) %>%
        rownames_to_column("gene") %>%
        filter(padj < 0.05 & abs(log2FoldChange) > 1.5) %>% 
        arrange(padj)
      
      if (nrow(res) == 0) {
        return(NULL)  # Return NULL if no DE genes are found
      }
      
      res$asv <- asv
      res$tlss_group <- tlss
      return(res)
    }) %>% bind_rows()
  }) %>% bind_rows()

  # Return combined results or an empty tibble if no results
  if (is.null(results) || nrow(results) == 0) {
    cat("[INFO] No differentially expressed genes found.\n")
    return(tibble())
  }

  return(results)
}

# Main -------------------------

# Analyze LE and NL skin 
rna_results <- analyzeRNAseq(rna, meta, lfc_thresh = 1, out_dir = file.path(tab_dir, "rna_seq"))

# Analyze ASV2 vs TLSS DE genes
asv_list <- c("ASV2")  # List of ASVs to test
asv_data <- read_delim(file.path(tab_dir, "micro", "micro_relabund.csv"))
asv2_de_results <- analyze_ASV_DE(rna, meta, asv_data, asv_list = c("ASV2"))
write_csv(asv2_de_results, file.path(tab_dir, "micro", "ASV2_DESeq_res_sig.csv"))


