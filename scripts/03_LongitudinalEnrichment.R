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
source(file.path(here::here(), "/scripts/00_config.R"))

#-------------------------------------------------------------------------------
# Helper functions
#-------------------------------------------------------------------------------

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
"rna" = read_delim(file.path(tab_dir, "02_SigFeatures_rna.csv")),
"micro"  = read_delim(file.path(tab_dir, "02_SigFeatures_micro.csv")),
"lipid" = read_delim(file.path(tab_dir, "02_SigFeatures_lipid.csv")),
"lipidSpecies" = read_delim(file.path(tab_dir, "02_SigFeatures_lipidSpecies.csv")) %>%
  mutate(feature = file.path(feature, "_lipidtype")), #Chol is same in lipid and lipidspecies, so cant combi
"cytokine"  = read_delim(file.path(tab_dir, "02_SigFeatures_cyto_all.csv")),
"nmf" = read_delim(file.path(tab_dir, "02_SigFeatures_nmf.csv")),
"bracken" = read_delim(file.path(tab_dir, "02_SigFeatures_bracken.csv"))
)

feature_groups <- list(
  flare = get_feature_groups("flare"),
  treat = get_feature_groups("treat")
)

df_feature_groups <- bind_rows(feature_groups, .id = "period")

write_csv(df_feature_groups, file.path(tab_dir, "03_LongitudinalFeatureGroups.csv"))

#-------------------------------------------------------------------------------
# RNA --------------------------------------------------------------------------
#-------------------------------------------------------------------------------

background_genes <-  read_delim(file.path(tab_dir, "01_rna_preprocessed.csv")) %>% pull("gene")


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

micro_taxa <- read_delim(file.path(tab_dir, "01_microbiome_preprocessed_taxa.csv"))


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

pdf(file.path(fig_dir, "fig_tab_sigMicrobiome.pdf"), width = 7, height = 10)
grid.arrange(table_plot)
dev.off()
