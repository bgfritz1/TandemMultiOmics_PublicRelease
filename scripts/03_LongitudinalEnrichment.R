## ---------------------------------------
##
## Script name: 00_AnalyzeLongitudinalDEpatterns.R
##
## Purpose of script:
## we observe both consistent and time-dependent changes in 
## the different -omic types. This scrips will perform enrichment
## based on the different groups observed. 
##
## Author: Blaine Fritz
##
## Date Created: 2024-07-24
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

#-------------------------------------------------------------------------------
# Helper functions
#-------------------------------------------------------------------------------

getMsigDB <- function(category, subcategories, species = "Homo sapiens"){
  require(msigdbr)
  
  db = msigdbr::msigdbr(species, category)
  message(paste0("Importing MsigDatabase: ", category), "\n")
  message("Possible Subcategories:")
  message(paste0(capture.output(table(db$gs_subcat)), collapse = "\n"), "\n")
  message("Selected subcategories: ", paste0(subcategories, collapse = ", "))
  
  ## Get Pathway DB of interest
  db = db[db$gs_subcat %in% subcategories,]

}

msigdb_enrichment <- function(pathway_DB, pathways, background_genes, genes_of_interest,
                              min_genes = 25, max_genes = 500, overlap_genes = 5) {
  
  #Optimized with ChatGPT
  
  enrichment_list <- vector("list", length(pathways))
  
  # Precompute lengths to avoid recalculating
  k <- length(genes_of_interest)
  bg_length <- length(background_genes)
  
  # Fast prefiltering of pathway gene sets based on size
  pathway_sizes <- sapply(pathways, function(p) sum(pathway_DB$gs_name == p))
  valid_pathways <- which(pathway_sizes >= min_genes & pathway_sizes <= max_genes)
  
  for (i in valid_pathways) {
    
    pathway <- pathways[i]
    ## genes in this pathway
    pathway_gene_set <- pathway_DB$human_ensembl_gene[fmatch(pathway, pathway_DB$gs_name)]
    
    # Intersect and setdiff computations using fastmatch for efficiency
    ## m, #overlapping genes in this pathway and background genes
    m <- length(fmatch(background_genes, pathway_gene_set, nomatch = 0L))
    ## x, #genes of interest in pathway
    x <- length(fmatch(genes_of_interest, pathway_gene_set, nomatch = 0L))
    
    if (x < overlap_genes) next  # Skip pathway if overlap is less than cutoff
    
    ## n, #genes in background but not in pathway 
    n <- bg_length - m
    
    ## The contingency table
    ## Inspired by: https://www.pathwaycommons.org/guide/primers/statistics/fishers_exact_test/
    ##                    genes_of_interest genes_NOT_of_interest  Total
    ## In_pathway               x                 m - x              m
    ## Not_in_pathway         k - x             n - (k - x)          n
    ## Total     
    
    # Create the contingency table
    contingency_table <- matrix(c(x, k - x, m - x, n - (k - x)), 
                                nrow = 2, ncol = 2, 
                                dimnames = list(c("In_pathway", "Not_in_pathway"),
                                                c("Genes_of_interest", "Genes_NOT_of_interest")))
    
    fisher_result <- fisher.test(contingency_table, alternative = "greater")
    
    # Extract intersecting genes in pathway
    gene_names_in_pathway <- paste(intersect(genes_of_interest, pathway_gene_set), collapse = ",")
    
    # Save details in a dataframe
    enrichment_result_df <- data.frame(
      pathway = pathway,
      BG_genes = bg_length,
      genes_in_pathway = length(pathway_gene_set),
      genes_in_path_and_BG = m,
      genes_of_interest = k,
      genes_of_interest_in_pathway = x,
      gene_names_in_pathway = gene_names_in_pathway,
      cont_n1 = x,
      cont_n2 = k - x,
      cont_n3 = m - x,
      cont_n4 = n - (k - x),
      CI_95 = paste0(signif(fisher_result$conf.int[1], 5), "-", signif(fisher_result$conf.int[2], 5)),
      odds_ratio = unname(fisher_result$estimate),
      p_val = fisher_result$p.value
    )
    
    enrichment_list[[i]] <- enrichment_result_df
  }
  
  # Remove NULL entries in the list before returning
  return(Filter(Negate(is.null), enrichment_list))
}

process_features <- function(list_feats, direction, period) {
  if(period == "flare"){
    list_feats_filtered <- lapply(list_feats, function(x) {
      x %>% filter(dir == direction & visit %in% c("01","03","05")) 
    })
    
    df <- lapply(list_feats_filtered, function(x) {
      x %>% select(visit, feature)
    }) %>% 
      bind_rows(.id = "type") %>% 
      mutate(value = 1) %>%  # Add a column to mark presence
      pivot_wider(names_from = visit, values_from = value, names_prefix = "V_", values_fill = 0) %>%  # Pivot to wide format
      column_to_rownames("feature")
    
    feature_list_group <- list(
      "early_persistent" = df %>% filter(V_01 == 1 & V_03 == 1 & V_05 == 1),
      "middle_persistent" = df %>% filter(V_01 == 0 & V_03 == 1 & V_05 == 1),
      "late_persistent" = df %>% filter(V_01 == 0 & V_03 == 0 & V_05 == 1),
      "late_transient" = df %>% filter(V_01 == 1 & V_03 == 1 & V_05 == 0),
      "early_transient" = df %>% filter(V_01 == 1 & V_03 == 0 & V_05 == 0),
      "middle_transient" = df %>% filter(V_01 == 0 & V_03 == 1 & V_05 == 0)
    )
  } else if(period == "treat"){
    list_feats_filtered <- lapply(list_feats, function(x) {
      x %>% filter(dir == direction & visit %in% c("06","08","10")) 
    })
    
    df <- lapply(list_feats_filtered, function(x) {
      x %>% select(visit, feature)
    }) %>% 
      bind_rows(.id = "type") %>% 
      mutate(value = 1) %>%  # Add a column to mark presence
      pivot_wider(names_from = visit, values_from = value, names_prefix = "V_", values_fill = 0) %>%  # Pivot to wide format
      column_to_rownames("feature")
    
    feature_list_group <- list(
      "early_persistent" = df %>% filter(V_06 == 1 & V_08 == 1 & V_10 == 1),
      "middle_persistent" = df %>% filter(V_06 == 0 & V_08 == 1 & V_10 == 1),
      "late_persistent" = df %>% filter(V_06 == 0 & V_08 == 0 & V_10 == 1),
      "late_transient" = df %>% filter(V_06 == 1 & V_08 == 1 & V_10 == 0),
      "early_transient" = df %>% filter(V_06 == 1 & V_08 == 0 & V_10 == 0),
      "middle_transient" = df %>% filter(V_06 == 0 & V_08 == 1 & V_10 == 0)
    ) 
  }
  

  
  return(feature_list_group)
}

get_feature_groups <- function(period){
  
  #Combine to a binary matrix
  feature_list_group_up <- process_features(list_feats, "UP", period = period) #visits 1,3,5
  feature_list_group_down <- process_features(list_feats, "DOWN", period = period) #visits 1,3,5
  
  # Feature Groups 
  df_feature_groups <- 
    lapply(list("UP" = feature_list_group_up,
                "DOWN" = feature_list_group_down), 
           function(x){
             df <- bind_rows(x, .id = "group")
             df %>% 
               as.data.frame() %>% 
               rownames_to_column("feature") %>% 
               select(group, feature, type)
           }) %>% bind_rows(.id = "dir")
  
 return(df_feature_groups)
}

run_enrichment <- function(feature_list, bg_genes){
  
  # Get databases for enrichment and background genes
  db_go <- getMsigDB(category = "C5", subcategories = "GO:BP") # GO Biological Processes
  
  # Get RNA features
  df <- feature_list %>% filter(type == "rna")
  
  # Helper function to run enrichment safely - thanks chatGPT
  run_enrichment_for_group <- function(group_name, direction){
    print(paste("Running Analysis on", direction, "regulated RNA features for group:", group_name))
    
    genes_of_interest <- df %>% filter(group == group_name & dir == direction) %>% pull("feature")
    
    if (length(genes_of_interest) == 0) {
      return(NULL)  # If no genes of interest, return NULL
    }
    
    pathways <- unique(db_go$gs_name)
    

    enrich <- msigdb_enrichment(db_go, pathways, bg_genes, genes_of_interest)
    
    
    if (length(enrich) == 0) {
      return(NULL)  # If no enriched pathways, return NULL
    }
    
    enrich <- do.call(rbind.data.frame, enrich)
    enrich$group <- group_name
    enrich$direction <- direction
    
    return(enrich)
  }
  
  # Run enrichment on upregulated genes
  go_enrichment_up <- lapply(unique(df$group), function(x) run_enrichment_for_group(x, "UP")) %>%
    bind_rows()  # Will safely handle NULLs
  
  # Run enrichment on downregulated genes
  go_enrichment_down <- lapply(unique(df$group), function(x) run_enrichment_for_group(x, "DOWN")) %>%
    bind_rows()  # Will safely handle NULLs
  
  # Combine results into a list and return
  out <- list("go_up" = go_enrichment_up, "go_down" = go_enrichment_down)
  
  return(out)
}

#-------------------------------------------------------------------------------
# Classify Features into longitudinal groups
#-------------------------------------------------------------------------------

## Import the significant features 

list_feats <- list(
"rna" = read_delim(paste0(tab_dir, "02_SigFeatures_rna.csv")),
"micro"  = read_delim(paste0(tab_dir, "02_SigFeatures_micro.csv")),
"lipid" = read_delim(paste0(tab_dir, "02_SigFeatures_lipid.csv")),
"lipidSpecies" = read_delim(paste0(tab_dir, "02_SigFeatures_lipidSpecies.csv")) %>%
  mutate(feature = paste0(feature, "_lipidtype")), #Chol is same in lipid and lipidspecies, so cant combi
"cytokine"  = read_delim(paste0(tab_dir, "02_SigFeatures_cyto_all.csv")),
"nmf" = read_delim(paste0(tab_dir, "02_SigFeatures_nmf.csv")),
"bracken" = read_delim(paste0(tab_dir, "02_SigFeatures_bracken.csv"))
)

feature_groups <- list(
  flare = get_feature_groups("flare"),
  treat = get_feature_groups("treat")
)

df_feature_groups <- bind_rows(feature_groups, .id = "period")

write_csv(df_feature_groups, paste0(tab_dir, "03_LongitudinalFeatureGroups.csv"))

#-------------------------------------------------------------------------------
# RNA --------------------------------------------------------------------------
#-------------------------------------------------------------------------------

background_genes <-  read_delim(paste0(tab_dir, "01_rna_preprocessed.csv")) %>% pull("gene")

go_enrichment_flare <- 
  run_enrichment(df_feature_groups %>% 
                   filter(period == "flare"), 
                 bg_genes = background_genes) %>%
  bind_rows()

go_enrichment_flare <- 
  run_enrichment(df_feature_groups %>% 
                   filter(period == "flare"), 
                 bg_genes = background_genes) %>%
    bind_rows()

go_enrichment_treat <- 
  run_enrichment(df_feature_groups %>% 
                   filter(period == "treat"), bg_genes = background_genes) %>%
    bind_rows()


write_csv(go_enrichment_flare, paste(tab_dir, "03_rna_GOenrich_flare.csv"))
write_csv(go_enrichment_treat, paste(tab_dir, "03_rna_GOenrich_treat.csv"))

#-------------------------------------------------------------------------------
# Microbiome - ########TO be moved sometime
#-------------------------------------------------------------------------------

micro_taxa <- read_delim(paste0(tab_dir, "01_microbiome_preprocessed_taxa.csv"))


df_micro_groups <- list_feats[["micro"]] %>% 
  filter(visit %in% c("01","03","05", "06", "08", "10")) %>%
  left_join(df_feature_groups, by = c("dir", "feature")) %>%
  left_join(micro_taxa %>% select("ASV", "Genus", "Species"), by = c("feature" = "ASV")) %>% 
  filter(baseMean>100)%>%
  arrange()%>%
  select(group, visit , dir, Genus,log2FoldChange, lfcSE, padj) 


table_plot <- tableGrob(df_micro_groups, 
                        theme = ttheme_minimal(
                          base_size = 6,
                          core = list(bg_params = list(fill = c("white", "lightgrey"))),
                          colhead = list(bg_params = list(fill = "grey")),
                          rowhead = list(bg_params = list(fill = "lightgrey"))
                        ))
test <- grid.arrange(table_plot)
#MAKE AN MA PLOT HIGHLIGHTING S AUREUS???

pdf(paste0(fig_dir, "fig_tab_sigMicrobiome.pdf"), width = 7, height = 10)
grid.arrange(table_plot)
dev.off()





