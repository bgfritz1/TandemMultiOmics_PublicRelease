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
                              min_genes=25, max_genes=85, overlap_genes=5){
  
  enrichment_list <- list()

    for(i in 1:length(pathways)){
    
    pathway <- pathways[i]
    
    ## genes in this pathway
    pathway_gene_set <- pathway_DB[pathway_DB$gs_name == pathway,]$human_ensembl_gene
    length(pathway_gene_set) 
    ## If the criteria for min and max #genes in a given pathway is not satified, 
    ## skip testing the current pathway
    if(length(pathway_gene_set) < min_genes || length(pathway_gene_set) > max_genes) next
    
    ## The contingency table
    ## Inspired by: https://www.pathwaycommons.org/guide/primers/statistics/fishers_exact_test/
    ##                    genes_of_interest genes_NOT_of_interest  Total
    ## In_pathway               x                 m - x              m
    ## Not_in_pathway         k - x             n - (k - x)          n
    ## Total                    k                 m + n - k          m + n
    
    ## m, #overlapping genes in this pathway and background genes for IBS
    m <- length(intersect(background_genes,pathway_gene_set))
    m ## 11
    
    ## n, #genes in background but not in pathway 
    n <- length(setdiff(background_genes,pathway_gene_set))
    n #12502
    
    ## x, #genes of interest in pathway 
    x <- length(intersect(pathway_gene_set,genes_of_interest))
    x ## 1
    ## If the overlap between genes of interest and the pathway is less than the overlap cut-off, 
    ## then skip testing the current pathway
    if(x < overlap_genes) next 
    
    # if(x > 0){
    #   gene_names_in_pathway = noquote(paste(intersect(pathway_gene_set,genes_of_interest), collapse = ","))
    # } else {
    #   gene_names_in_pathway = ""
    # }
    ## Extract list of genes in the genes of interest that are included in the pathway. 
    gene_names_in_pathway = noquote(paste(intersect(pathway_gene_set,genes_of_interest), collapse = ","))
    
    ## k, total #genes in genes list of interest
    k <- length(genes_of_interest)
    k #839
    
    ## Build the contigency table
    contingency_table <- matrix(c(x, k-x, m-x, n-(k-x)), #matrix is filled along the column by default
                                nrow = 2, ncol = 2, 
                                dimnames = list(c("In_pathway","Not_in_pathway"),
                                                c("Genes_of_interest","Genes_NOT_of_interest"))
    )
    
    contingency_table
    
    
    fisher_result <- fisher.test( contingency_table, alternative = "greater")
    
    ## save details in a dataframe
    enrichment_result_df <- data.frame( pathway = pathway,
                                        BG_genes = length(background_genes),
                                        genes_in_pathway = length(pathway_gene_set),
                                        genes_in_path_and_BG = m,
                                        genes_of_interest = k,
                                        genes_of_interest_in_pathway = x,
                                        gene_names_in_pathway = gene_names_in_pathway,
                                        ## fill in contingency table entries: x, k-x, m-x, n-(k-x) for z-score computation.
                                        cont_n1 = x,
                                        cont_n2 = k-x,
                                        cont_n3 = m-x,
                                        cont_n4 = n-(k-x),
                                        CI_95 = paste0(signif(fisher_result$conf.int[1],5),"-",signif(fisher_result$conf.int[2],5)),
                                        odds_ratio = unname(fisher_result$estimate),
                                        p_val = fisher_result$p.value
    )
    
    enrichment_list[[i]] <- enrichment_result_df
    
  }
  
  return(enrichment_list)
  
}

process_features <- function(list_feats, direction) {
  list_feats_filtered <- lapply(list_feats, function(x) {
    x %>% filter(dir == direction)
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
  
  return(feature_list_group)
}

## -----------------------------------------------------------------------------

## Import the significant features 

list_feats <- list(
"rna" = read_delim(paste0(tab_dir, "00_SigFeatures_rna.csv")),
"micro"  = read_delim(paste0(tab_dir, "00_SigFeatures_micro.csv")),
"lipid" = read_delim(paste0(tab_dir, "00_SigFeatures_lipid.csv")),
"cytokine"  = read_delim(paste0(tab_dir, "00_SigFeatures_cyto.csv")),
"nmf" = read_delim(paste0(tab_dir, "00_SigFeatures_nmf.csv")),
"bracken" = read_delim(paste0(tab_dir, "00_SigFeatures_bracken.csv"))
)


#Combine to a binary matrix

feature_list_group_up <- process_features(list_feats, "UP")
feature_list_group_down <- process_features(list_feats, "DOWN")

#Get databases for enrichment

db_go <- getMsigDB(category = "C5", subcategories = "GO:BP") # GO Biological Processes
db_immune <- getMsigDB(category = "C7", subcategories = "IMMUNESIGDB")

#Get backgroud genes 
background_genes <- read_delim(paste0(tab_dir, "01_rna_preprocessed.csv")) %>% pull("gene")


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

write_csv(df_feature_groups, paste0(tab_dir, "00_LongitudinalFeatureGroups.csv"))

#-------------------------------------------------------------------------------
# RNA --------------------------------------------------------------------------
#-------------------------------------------------------------------------------

go_enrichment_up <- lapply(feature_list_group_up, function(x){
  print("Running Analysis")

  genes_of_interest <- rownames(x)[x$type == "rna"]
  pathways <- unique(db_go$gs_name)
  
  enrich <- msigdb_enrichment(db_go, pathways, background_genes, genes_of_interest)  
  enrich <- do.call(rbind.data.frame, enrich)
  enrich$padj <- p.adjust(enrich$p_val, method = "BH")
  return(enrich)
})

go_enrichment_down <- lapply(feature_list_group_down, function(x){
  print("Running Analysis")
  
  genes_of_interest <- rownames(x)[x$type == "rna"]
  pathways <- unique(db_go$gs_name)
  
  enrich <- msigdb_enrichment(db_go, pathways, background_genes, genes_of_interest)  
  enrich <- do.call(rbind.data.frame, enrich)
  enrich$padj <- p.adjust(enrich$p_val, method = "BH")
  return(enrich)
})


#-------------------------------------------------------------------------------
# Plot Group Time Trajectories
#-------------------------------------------------------------------------------

meta <- 
  read_delim(paste0(tab_dir, "01_metadata_samples.csv")) %>%
  column_to_rownames("sample")


data_sets <- list(
rna = read_delim(paste0(tab_dir, "01_rna_preprocessed.csv")) %>% 
  column_to_rownames("gene"),

micro =  
  read_delim(paste0(tab_dir, "01_microbiome_preprocessed_otu_Genus.csv")) %>%
  column_to_rownames("sample") %>%
  t(), #for clustering, columns should be samples

lipid = 
  read_delim(paste0(tab_dir, "01_lipid_preprocessed.csv")) %>%
  column_to_rownames("feature"), #Columns already samples

nmf = 
  read_delim(paste0(tab_dir, "01_nmf_preprocessed.csv")) %>%
  column_to_rownames("Study_ID") %>%
  t() %>% data.frame(),#for clustering, columns should be samples

cyto = read_delim(paste0(tab_dir, "01_cyto_preprocessed.csv")) %>%
  column_to_rownames("sample") %>%
  t() %>% data.frame()
)


#Get feature info and group 

feature_groups <- bind_rows(list("DOWN" = bind_rows(feature_list_group_down, .id = "type"),
                                 "UP" = bind_rows(feature_list_group_up, .id = "type")),
                            .id = "dir") %>% rownames_to_column("feature") %>% 
  select(feature, dir, type) 

#Add feature groups to main data 

#Get all L2FC values 

sig_rna <- getSignificantFeatures(data_sets[["rna"]], meta, type = "rna", p_thresh = rna_DEseq_pval_cutoff,
                                  lfc_thresh = rna_DEseq_absL2FC, return_all_features = T)


test <- sig_rna %>%
  bind_rows(.id = "visit") %>% 
  select(visit, feature, log2FoldChange) %>% 
  left_join(feature_groups, by = "feature") %>% 
  filter(feature %in% feature_groups$feature) %>% 
  filter(visit %in% c("Visit_01_LEvsNL", "Visit_03_LEvsNL", "Visit_05_LEvsNL")) %>%
  filter(dir == "UP") %>%
  ggplot(aes(x=visit, y = log2FoldChange))+
  geom_boxplot(outlier.shape = NA)+
  geom_smooth(method = "loess", se = FALSE, span = 0.5)+
  facet_wrap(~type, ncol = 2, scales = "free_y")


ggsave("scratch/test.png", height = 10, width = 10, units = "in")



