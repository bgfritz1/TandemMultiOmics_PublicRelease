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
                              min_genes=25, max_genes=500, overlap_genes=5){
  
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
  
  #Get background genes 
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

## -----------------------------------------------------------------------------

## Import the significant features 

list_feats <- list(
"rna" = read_delim(paste0(tab_dir, "02_SigFeatures_rna.csv")),
"micro"  = read_delim(paste0(tab_dir, "02_SigFeatures_micro.csv")),
"lipid" = read_delim(paste0(tab_dir, "02_SigFeatures_lipid.csv")),
"lipidSpecies" = read_delim(paste0(tab_dir, "02_SigFeatures_lipidSpecies.csv")) %>%
  mutate(feature = paste0(feature, "_lipidtype")), #Chol is same in lipid and lipidspecies, so cant combi
"cytokine"  = read_delim(paste0(tab_dir, "02_SigFeatures_cyto.csv")),
"nmf" = read_delim(paste0(tab_dir, "02_SigFeatures_nmf.csv")),
"bracken" = read_delim(paste0(tab_dir, "02_SigFeatures_bracken.csv"))
)


df_feature_groups_flare <- get_feature_groups("flare")
df_feature_groups_treat <- get_feature_groups("treat")

write_csv(df_feature_groups_flare, paste0(tab_dir, "03_LongitudinalFeatureGroups_flare.csv"))
write_csv(df_feature_groups_treat, paste0(tab_dir, "03_LongitudinalFeatureGroups_treat.csv"))


#-------------------------------------------------------------------------------
# RNA --------------------------------------------------------------------------
#-------------------------------------------------------------------------------

background_genes <-  read_delim(paste0(tab_dir, "01_rna_preprocessed.csv")) %>% pull("gene")

go_enrichment_flare <- 
  run_enrichment(df_feature_groups_flare, bg_genes = background_genes) %>%
    bind_rows()

go_enrichment_treat <- 
  run_enrichment(df_feature_groups_treat, bg_genes = background_genes) %>%
    bind_rows()

# Enrichment plots - Flare 

enrich_plots_flare <- go_enrichment_flare %>% 
  select(group, direction, pathway, genes_of_interest_in_pathway, p_val) %>% 
  group_by(group, direction) %>% 
  arrange(p_val) %>% 
  slice_min(p_val, n = 5) %>% 
  mutate(pathway_ordered = fct_reorder(pathway, -log10(p_val)))

enrich_plt_flare <- enrich_plots_flare %>% 
  mutate(group = gsub("_", "\n", group)) %>%
  ggplot(aes(x = -log10(p_val), y = pathway_ordered, fill = direction))+
    geom_bar(stat = "identity")+
    facet_grid(group ~ . , scales = "free", space = "free")

enrich_plt_treat <- enrich_plots_treat %>% 
  mutate(group = gsub("_", "\n", group)) %>%
  ggplot(aes(x = -log10(p_val), y = pathway_ordered, fill = direction))+
  geom_bar(stat = "identity")+
  scale_y_discrete(labels = function(x) str_wrap(x, width = 10)) +
  facet_grid(group ~ . , scales = "free", space = "free")



pdf(paste0(fig_dir, "Figure3A_GOTreat.pdf"), width = 15, height = 10)
enrich_plt_treat
dev.off()

pdf(paste0(fig_dir, "Figure3A_GOFlare.pdf"),width = 15, height = 10)
enrich_plt_flare
dev.off()


#-------------------------------------------------------------------------------
# Microbiome
#-------------------------------------------------------------------------------
micro_taxa <- read_delim(paste0(tab_dir, "01_microbiome_preprocessed_taxa.csv"))


df_micro_groups <- list_feats[["micro"]] %>% 
  filter(visit %in% c("01","03","05", "06", "08", "10")) %>%
  left_join(df_feature_groups, by = c("dir", "feature")) %>%
  left_join(micro_taxa %>% select("ASV", "Genus", "Species"), by = c("feature" = "ASV")) %>% 
  filter(baseMean>100)%>%
  arrange(desc(baseMean))%>%
  select(group, visit , dir, Genus,log2FoldChange, lfcSE, padj) 


table_plot <- tableGrob(df_micro_groups[1:3,], 
                        theme = ttheme_minimal(
                          base_size = 6,
                          core = list(bg_params = list(fill = c("white", "lightgrey"))),
                          colhead = list(bg_params = list(fill = "grey")),
                          rowhead = list(bg_params = list(fill = "lightgrey"))
                        ))
test <- grid.arrange(table_plot)
#MAKE AN MA PLOT HIGHLIGHTING S AUREUS???

pdf("scratch/test.pdf", width = 7, height = 5)
grid.arrange(table_plot)
dev.off()

#-------------------------------------------------------------------------------
# Cytokine and NMF 
#-------------------------------------------------------------------------------

plt_cyto_groups <- list_feats[["cytokine"]] %>% 
  left_join(df_feature_groups, by = c("dir", "feature")) %>%
  filter(visit %in% c("01","02","03","04","05"))%>%
ggplot(aes(x=feature, y = estimate, shape = visit))+
  geom_point(size = 1)+
  geom_hline(yintercept = 0)+
  geom_hline(yintercept = c(-1,1), linetype = "dashed")+
  scale_y_continuous(limits = c(-5,5), breaks = scales::pretty_breaks(n=8))+
  labs(y = "Log2FoldChange: LE-NL", x = "Cytokine",
       title = "Persistent Cytokine Effects")+
  theme(axis.text = element_markdown(size = 8),
        axis.title = element_markdown(size = 8),
        title = element_markdown(size = 8)) 


pdf(paste0(fig_dir, "Figure3_sig_cyto_Flare.pdf"), width = 4, height = 2)
plt_cyto_groups
dev.off()

plt_cyto_groups <- list_feats[["cytokine"]] %>% 
  left_join(df_feature_groups, by = c("dir", "feature")) %>%
  filter(visit %in% c("06","07","08","09","10"))%>%
  ggplot(aes(x=feature, y = estimate, shape = visit))+
  geom_point(size = 1)+
  geom_hline(yintercept = 0)+
  geom_hline(yintercept = c(-1,1), linetype = "dashed")+
  scale_y_continuous(limits = c(-5,5), breaks = scales::pretty_breaks(n=8))+
  labs(y = "Log2FoldChange: LE-NL", x = "Cytokine",
       title = "Persistent Cytokine Effects")+
  theme(axis.text = element_markdown(size = 8),
        axis.title = element_markdown(size = 8),
        title = element_markdown(size = 8)) 


pdf(paste0(fig_dir, "Figure3_sig_cyto_Treat.pdf"), width = 4, height = 2)
plt_cyto_groups
dev.off()

#-------------------------------------------------------------------------------
# Lipids 
#-------------------------------------------------------------------------------


# For easier interpretation - look at lipid types 

plt_LipidSpecies_groups <- list_feats[["lipidSpecies"]] %>% 
  left_join(df_feature_groups, by = c("dir", "feature")) %>%
  filter(visit %in% c("01","02","03","04","05")) %>% 
  mutate(feature = gsub("_lipidtype", "", feature)) %>%
  ggplot(aes(x=fct_reorder(feature, estimate), y = estimate, shape = visit))+
  geom_point()+
  geom_hline(yintercept = 0)+
  geom_hline(yintercept = c(-1,1), linetype = "dashed")+
  labs(y = "Mean log2FoldChange: LE-NL", x = "Lipid Type")
  

ggsave(paste0(fig_dir, "Figure3_sig_LipidSpecies_Flare.pdf"), width = 6, height = 2)

plt_LipidSpecies_groups <- list_feats[["lipidSpecies"]] %>% 
  left_join(df_feature_groups, by = c("dir", "feature")) %>%
  filter(visit %in% c("06","07","08","09","10")) %>% 
  mutate(feature = gsub("_lipidtype", "", feature)) %>%
  ggplot(aes(x=fct_reorder(feature, estimate), y = estimate, shape = visit))+
  geom_point()+
  geom_hline(yintercept = 0)+
  geom_hline(yintercept = c(-1,1), linetype = "dashed")+
  labs(y = "Mean log2FoldChange: LE-NL", x = "Lipid Type")


ggsave(paste0(fig_dir, "Figure3_sig_LipidSpecies_Treat.pdf"), width = 6, height = 2)



