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

# Vector of all required packages for the project
required_packages <- c(
  "ape", "biomaRt", "broom", "broom.mixed", "circlize", "conflicted", "cowplot", 
  "forcats", "ggplot2", "ggplotify", "ggrepel", "ggsci", "ggtext", "ggpubr", "grid", 
  "here", "immunarch", "knitr", "lmerTest", "magick", "matrixStats", "microViz", 
  "nlme", "patchwork", "pheatmap", "phyloseq", "readr", "readxl", "reshape2", 
  "rmarkdown", "scales", "scico", "vegan", "ComplexHeatmap", "DESeq2", "msigdbr", "BiocParallel",
  "PCAtools", "tidyr", "tidyverse", "compositions", "pdftools", "gridExtra", "tidytext", 
  "ggVennDiagram","pandoc", "rticles", "kableExtra", "parameters", "broom.mixed","gtsummary",
  "bookdown"
)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    tryCatch({
      BiocManager::install(pkg, ask = FALSE)
    }, error = function(e) {
      install.packages(pkg)
    })
  }
  pkg_name <- paste0("package:", pkg)
  if (!(pkg_name %in% search())) {
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
}


# Explicitly resolve conflicts for functions used in the codebase
conflict_prefer_all("dplyr", quiet = TRUE)
conflict_prefer("biplot", "PCAtools", quiet = TRUE)
conflict_prefer("pca", "PCAtools", quiet = TRUE)
conflict_prefer("screeplot", "PCAtools", quiet = TRUE)
conflict_prefer("as.factor", "base", quiet = TRUE)
conflict_prefer("dist", "compositions", quiet = TRUE)
conflict_prefer("unname", "base", quiet = TRUE)
conflict_prefer("cor", "stats", quiet = TRUE)
conflict_prefer("var", "stats", quiet = TRUE)
conflict_prefer("%*%", "base", quiet = TRUE)

#--------------------------------------------
# Set seed
#--------------------------------------------
project_seed <- 100

#--------------------------------------------
# Set Directories
#--------------------------------------------

base_dir = here::here()
out_dir = file.path(here::here(), "results")
fig_dir = file.path(out_dir, "generated_figures")
tab_dir = file.path(out_dir, "generated_data")
rds_dir = file.path(out_dir, "generated_rds")


meta_sample_path = paste0(tab_dir, "01_meta_samples.csv")

# Check that output dirs exist and create if not

for(dir in file.path(c(out_dir, fig_dir, tab_dir, rds_dir))){
  if (!dir.exists(dir)) {dir.create(dir, recursive = T)}
}

#--------------------------------------------
# Set Directories
#--------------------------------------------

## Set up File import

file_paths <- list(
  metadata_ad = "data/TANDEMMikrobiom_DATA_2024-02-27_1329.csv",
  metadata_ctrl = "data/TANDEMMikrobiomRASKK-ClinicalDataControls_DATA_2024-04-17_1335.csv",
  rna_counts = "data/count_matrix.tsv",
  rna_key = "data/rna_sample_key.tsv",
  rna_pools = "data/rna_index_pools.csv",
  micro_taxa = "data/taxa-sp.RDS",
  micro_counts = "data/seqTab.nochimeras.RDS",
  mixcr_base = "data/mixcr",
  mixcr_data = "data/mixcr/df_mixcr_clones.csv",
  mixcr_qc = "data/mixcr/df_mixcr_qc.csv",
  cyto = "data/Kopi af Result file MSD_Cytokiner.xlsx",
  nmf = "data/NMF_Rformatted_CORRECTED.tsv",
  bracken = "data/bac_count_table.csv",
  lipid = "data/A1_Data_Q-VP231011_861-1.xlsx",
  gene_list = "data/20240522_AllGenes.csv" # getEnsemblGenes(values = rna$gene) #If you want to generate the genes again
)

#--------------------------------------------
# Set Preprocessing Parameters
#--------------------------------------------


preprocessing_params <- list(
  "rna" = list(
    min_counts = 20000000, #Remove samples with less reads
    min_thresh = 20, #Genes must have > thresh counts in at least min_group samples
    min_group = 40, #Genes must be present in at least 40 samples
    excl_samples = c("TM_12_03_RNA_NL",
                     "TM_09_01_RNA_NL" #This sample got 10x more reads than any other samples, 
                     #"TM_03_05_RNA_LE" #Seqd in Pool3 and Pool7...Not sure which was used. Will need to remove one of the from pool info.
                     #"TM_02_01_RNA_LE",
    ),
    gene_biotypes = c("protein_coding"),
    remove_outliers = T,
    outlier_pcs = 2,
    outlier_sd_thresh = 5,
    gene_colname = "gene"
  ),
  "micro" = list(
    excl_samples = NULL, #Don't exclude any samples
    min_thresh = 20, #Taxa must have > thresh counts in at least min_group samples
    min_group = 5, #Genes must be present in at least 20 samples
    remove_outliers = T,
    outlier_pcs = 2,
    outlier_sd_thresh = 5
  ),
  "bracken" = list(
    excl_samples = "TM_09_01_RNA_NL", # got 10x more reads than any other samples
    min_thresh = 0,
    min_group = 10,
    remove_outliers = T,
    outlier_pcs = 2,
    outlier_sd_thresh = 5
  ),
  "nmf" = list(
    excl_samples = NULL, #Don't exclude any samples
    remove_outliers = T,
    outlier_pcs = 2,
    outlier_sd_thresh =5
  ),
  "cyto" = list(
    excl_samples = NULL, #Don't exclude any samples
    remove_outliers = T,
    outlier_pcs = 2,
    outlier_sd_thresh = 5
  ),
  "lipid" = list(
    excl_samples = c(
      "TM_41R_01_NMF_SK"), #All Values are NA
    thresh = 0,
    min_group = 41,
    remove_outliers = T,
    outlier_pcs = 2,
    outlier_sd_thresh = 5
  ),
  "metadata" = list(
    excl_samples = c("TM_12_03_RNA_NL") # This listed in both pool3 and 7. Need to figure out before including
  )
)



rna_DEseq_pval_cutoff <- 0.05
rna_DEseq_absL2FC <- 1.5

#lipid 

lipid_pval_cutoff <- 0.05
lipid_absL2FC <- 1.5

#--------------------------------------------
# Potential Outliers
#--------------------------------------------
exclude_samples<-c(
#"TM_41R_01_NMF_SK", #All values are NA
#"TM_01_03_RNA_LE",
#"TM_01_05_RNA_LE", 
#"TM_03_05_RNA_LE",
#"TM_02_05_RNA_LE",
#"TM_02_01_RNA_LE",
#"TM_04_05_RNA_LE",
#"TM_04_03_RNA_LE",
#"TM_12_03_RNA_NL" 
)

#--------------------------------------------
# Set white theme for all figures
#--------------------------------------------

theme_set(theme_minimal()+
            theme(
              panel.background = element_rect(fill = "transparent", colour = NA), # bg of the panel
              plot.background = element_rect(fill = "transparent", colour = NA), # get rid of legend bg
              legend.background = element_rect(fill = "transparent", colour = NA), 
              legend.key = element_rect(fill = "transparent", color = NA),
              legend.text=element_markdown(size=8),
              legend.title = element_text(size = 8),
              axis.text = element_markdown(size = 8),
              axis.title = element_markdown(size = 8),
              strip.text = element_text(size = 8)))

fig_padding = 15

#--------------------------------------------
# Set colors for Skin types 
#--------------------------------------------

# Skin Type 
SkinTypeCols <- c("SK" = '#5fc000',"NS" = '#842cc0', "NL" = '#13c0be',"LE" = '#d01816')
SkinTypeLabels <- c("SK"= "Non-AD Control", "NS" = "Nasal Swab", "NL" = "NL", "LE" = "LE")

# Visit 
VisitLabels <- c("01","02","03","04","05","06","07", "08", "09", "10")
VisitCol_fun <- circlize::colorRamp2(c(1, 5, 10), scico::scico(3,palette="managua"))
VisitCols <- VisitCol_fun(seq(1,10))
names(VisitCols) <- VisitLabels

rna_visits <- c("01","03","05","06","08","10")

#Study_Period Colors 

StudyPeriodCols <- c("control" = "#5fc000", "treatment" = "#13c0be", "flare" = "#d01816")

#TLSS scale 
TLSSCol_fun <- circlize::colorRamp2(c(0, 12), scico::scico(2,palette="buda"))
TLSS_cols <- TLSSCol_fun(seq(0,12))
names(TLSS_cols) <- paste0(seq(0,12))

#TLSS_cluster_cols 
TLSS_clust_cols <- c("1" = "#ea494b", "2" = "#295070", "3" = "#4dae4a")

#Flare Progression Colors
flare_progression_cols <- c("optimal" = "#1A9850", "early_onset" = "#D73027", "low_responder" = "#FDCB58")

#Store these in a vector c("var_name" = Color Palette)
colors <- list("skin_type" = c(SkinTypeCols), 
               "visit" = c(VisitCols))

#--------------------------------------------
# Helper Functions
#--------------------------------------------


## Load Required Functions 

importRNA <- function(count_path, key_path) {
  rna <- read_delim(count_path)
  key <- read_delim(key_path)
  colnames(rna)[2:ncol(rna)] <- standardizeNames(colnames(rna)[2:ncol(rna)], type = "rna", rna_key = key)
  return(rna)
}

importBracken <- function(count_path, key_path) {
  brack <- read_delim(count_path)
  key <- read_delim(key_path)
  colnames(brack)[2:ncol(brack)] <- standardizeNames(colnames(brack)[2:ncol(brack)], 
                                                     type = "rna", rna_key = key) #rna works for bracken data too 
  
  colnames(brack) <- gsub("RNA", "BRACKEN", colnames(brack))
  return(brack)
}

import16S <- function(taxa, seqtab) {
  taxa <- read_rds(taxa)
  otu <- read_rds(seqtab)
  row.names(otu) <- standardizeNames(row.names(otu), type = "16S")
  ps <- phyloseq::phyloseq(otu_table(otu, taxa_are_rows = FALSE), tax_table(taxa))

  tax_seqs <- taxa_names(ps)
  phyloseq::taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
  tax_asvs <- taxa_names(ps)

  df_tax_seqs <- data.frame(ASV = tax_asvs, seq = tax_seqs)
  
  write_csv(df_tax_seqs, file.path(tab_dir, "01_micro_taxSeqs.csv"))

  return(ps)
}

importCytokine <- function(path, sheet_name="Results") {
  
  targets <- c("IL-18",
               "IL-22" ,
               "IL-31" ,
               "IL-33" ,
               "IL-8"  ,
               "IP-10" ,
               "MDC"   , 
               "MIP-3alpha",
               "TARC"  ,
               "VEGF-A",
               "IL-1alpha" ,
               "IL-1RA")
  
  ugly_data <- readxl::read_excel(path, sheet = sheet_name)
  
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
  
  cyto <- data_tidy %>%
    dplyr::select("target", "sample", "Conc_ProteinCorrected_pg/µg") %>%
    pivot_wider(names_from = target, values_from = "Conc_ProteinCorrected_pg/µg") %>%
    mutate(sample = standardizeNames(sample, "cyto")) %>%
    mutate_at(vars(-sample), as.numeric)
  
  return(cyto)
}

importNMF <- function(path) {
  nmf <- read_delim(path)
  nmf <- nmf %>%
    mutate(Study_ID = standardizeNames(Study_ID, "nmf")) %>%
    dplyr::select(Study_ID, ends_with("_corrected")) %>% 
    mutate(across(where(is.character), ~na_if(., "**"))) %>% # Convert ** (missing samples) to NA
    mutate(across(!Study_ID, as.numeric))
  return(nmf)
}

importLipid <- function(lipid_excel_path){
  df <- readxl::read_excel(lipid_excel_path,
                           sheet = "pmol data")
  
  header <- readxl::read_excel(lipid_excel_path, 
                               sheet="header") 
  #Format names
  
  #Named vector(tibble) where names are id's in lipid data and 
  #values are "tandem-like" ID's
  ids <- readxl::read_excel(lipid_excel_path, 
                            sheet="header") %>% 
    pivot_longer(!shortname, 
                 names_to = "short_id", 
                 values_to = "tandem_id") %>% 
    filter(shortname=="fullname") %>%
    select(!shortname) %>% 
    separate_wider_delim(tandem_id, delim = "-", 
                         names = c("project", "patient", "day", "type", "tape_nr")) %>%
    mutate(type = case_when(
      type == "TL" ~ "LE",
      type == "TN" ~ "NL",
      type == "T" ~ "SK"
    )) %>% 
    mutate(tandem_id = paste(project, patient, day, "LIPID", type, sep = "_")) %>%
    select(short_id, tandem_id )
  
  ids_lookup <- c(ids$tandem_id) 
  names(ids_lookup) <- ids$short_id
  
  new_colnames <- unlist(lapply(colnames(df)[3:ncol(df)], function(x) ids_lookup[[x]]))
  
  # Add names to data 
  colnames(df)[3:ncol(df)] <- new_colnames
  

  df[is.na(df)] <- 0 #Replace NA values with zero 
  
  out <- df %>% select(-class) #class already in feature name
  return(out)
  
}

standardizeNames <- function(names, type, rna_key=NULL) {
  type <- tolower(type)
  data_names <- toupper(names) #Sample names from data
  
  if (type == "rna") {
    if (is.null(rna_key)) {
      stop("RNA key is required for RNA standardization.")
    }
    key <- 
      rna_key %>%
      separate_wider_delim(sample_id, 
                           names = c("study_ID", "patient_id", "visit", "sample_type", "skin_type"),
                           delim = "-") %>%
      mutate(clean_id = paste("TM", patient_id, visit, type, skin_type, sep = "_"))
    
    lookup <- toupper(key$clean_id)
    names(lookup) <- key$rna_seq_id
    
  } else if (type == "16s") {
    key <- 
      data.frame("old" = data_names) %>%
      separate_wider_regex(old, 
                           patterns = c(study_id = "TM", patient_id = "[0-9]{2}R?", 
                                        visit = "[0-9]{2}", sample_type = "S", skin_type = ".*")) %>%
      mutate(skin_type = case_when(skin_type == "NA" ~ "NS",
                                   TRUE ~ skin_type)) %>%
      mutate(clean_id = paste(study_id, patient_id, visit, type, skin_type, sep = "_"))
    
    lookup <- toupper(key$clean_id)
    names(lookup) <- names
    
  } else if (type %in% c("cyto", "nmf")) {
    key <- 
      data.frame("old" = data_names) %>%
      separate_wider_regex(old, 
                           pattern = c(study_id = "TM", "_|-", patient_id = "[0-9]+R?", "_|-", 
                                       visit = "[0-9]+", "_|-", skin_type = "T+L?N?", "_|-", 
                                       tape_nr = ".*")) %>%
      mutate(skin_type = case_when(skin_type == "TL" ~ "LE", 
                                   skin_type == "TN" ~ "NL", 
                                   skin_type == "T" ~ "SK",
                                   TRUE ~ skin_type)) %>%
      mutate(clean_id = paste(study_id, patient_id, visit, {{type}}, skin_type, sep = "_"))
    
    lookup <- toupper(key$clean_id)
    names(lookup) <- names
  } else {
    stop("Invalid type specified.")
  }
 
  return(lookup[names])
  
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

preprocessMetadata <- function(meta, sample_list=NULL, type=c("samples", "inclusion"), excl_samples){
  if(type=="samples"){
    df_sample<-
      tibble("sample" = sample_list) %>% 
      separate_wider_delim("sample", 
                           delim = "_", 
                           names = c(NA, "study_id", "visit", "analysis", "skin_type"),
                           cols_remove =F) %>%
      mutate(record_id = str_extract(sample, "TM_[0-9]+R?_[0-9]+"),
             study_id = str_pad(study_id, width = 2, pad = 0, side = "left"), 
             type = case_when(
               analysis == "RNA" ~ "biops",
               analysis == "16S" ~ "swab",
               analysis == "CYTO" ~ "tape",
               analysis == "NMF" ~ "tape"
             ),
             study_period = case_when(
               (skin_type %in% c("LE", "NL") & 
                  (visit %in% c("01", "02", "03", "04", "05"))) ~ "flare",
               (skin_type %in% c("LE", "NL")) & 
                 (visit %in% c("06", "07", "08", "09", ("10"))) ~ "treatment",
               skin_type %in% c("NS", "SK") ~ "control"
             ), 
             visit_rel = as.numeric(visit),
             visit_rel = case_when(
              visit_rel > 5 ~ visit_rel - 5,
              TRUE ~ visit_rel)
      )  %>%
      relocate(study_period, .before = type)
    
    df_location <- 
      meta %>%
      select(record_id, 
             #Swabs=======
             swab_LE_side = swab_loc,#L/R lesional skin swab
             swab_LE_location = lokalisation_biopsi, # Lesional SWAB!!! location 1-11
             swab_NL_side = swab_loc_2,#L/R non-lesional skin swab
             swab_NL_location = lokalisation_biopsi_4,# Non-lesional SWAB!! sampling area 1-11
             #Tapes========
             tape_LE_side = tape_ve_ho_lesional,# L/R lesional tape-strip 
             tape_LE_location = tape_lok, # Lesional tape-strip sampling area 1-11
             tape_NL_side = tape_ve_ho_lesional_2, # L/R non-lesional tape-strip 
             tape_NL_location = tape_lok_2, # Non-lesional tape-strip sampling area 1-11
             #Biopsy========
             biops_LE_side = h_ve_2, # L/R lesional biopsy
             biops_LE_location = lokalisation_biopsi_3, # Lesional biopsy sampling area 1-11
             biops_NL_side = h_ve,# L/R non-lesional biopsy
             biops_NL_location = lokalisation_biopsi_2) %>% # Non-lesional biopsy sampling area 1-11
      pivot_longer(!record_id, names_sep = "_", names_to = c("type", "skin_type", "variable")) %>%
      pivot_wider(names_from = "variable") %>%
      filter(!(is.na(side)&is.na(location))) %>%
      mutate(record_id = gsub("-", "_", record_id))
    
    
    df_severity <- 
      meta %>% 
      select(record_id, area, 
             contains("tlss"),
             contains("easi"),
             matches("score_(head|trunk|ue|le)"),
             -easitlssnrs_complete, pos_itch, contains("poem"), -poem_complete,
             contains("dlqi"), -dlqi_complete) %>%
      mutate(
        skin_type = "LE", 
        across(matches("score_(head|trunk|ue|le)"), as.numeric), 
        record_id = gsub("-", "_", record_id)
        ) %>% 
      rename(
        tlss_erythema = tlss_erythem, 
        tlss_lichenif = tlss_lichen,
        tlss_crusting = tlss_skorpe         
      )
      
    df_treatment_week2 <- 
      meta %>% 
      select(record_id, visit,
             contains("ecz_steroid_week2")
      ) %>% 
      filter(as.numeric(visit) > 5) %>%
      mutate(skin_type = "LE") %>%
      relocate(skin_type, .after = visit) %>% 
      mutate(record_id = gsub("-", "_", record_id))
    
    out <- 
      df_sample %>%
      left_join(df_location, by = c("record_id", "type","skin_type")) %>%
      left_join(df_severity, 
                by = c("record_id", "skin_type")) %>%
      left_join(df_treatment_week2, by = c("record_id", "visit", "skin_type")) %>%
      filter(!sample %in% excl_samples)
    
  } else if (type == "inclusion"){
    out <- 
      meta %>%
        filter(grepl("TM-[0-9]+R*-(01|0[6-9]+|10)", record_id))  %>% #inclusion data collected on D1
        mutate("participant_type" = ifelse(grepl("R", record_id), 
                                           "control", "ad"),
               .before = "age18") %>%
        select(study_id, record_id, visit, participant_type, caucasian, age, height, weight, gender, 
               moist, moist_time, 
               diag.firstAD = ecz_docage,
               ecz.current.loc_hovedbund = eczema_loc_18m___1,
               ecz.current.loc_kinderne = eczema_loc_18m___2,
               ecz.current.loc_panden = eczema_loc_18m___3,
               ecz.current.loc_hagen = eczema_loc_18m___4,
               ecz.current.loc_halsen = eczema_loc_18m___5,
               ecz.current.loc_hænderne = eczema_loc_18m___6,
               ecz.current.loc_fødderne = eczema_loc_18m___7,
               ecz.current.loc_albuebøjninger = eczema_loc_18m___8,
               ecz.current.loc_knæbøjninger = eczema_loc_18m___9,
               ecz.current.loc_skulderregioner = eczema_loc_18m___10,
               ecz.current.loc_brystkassen = eczema_loc_18m___11,
               ecz.current.loc_maven = eczema_loc_18m___12,
               ecz.current.loc_ryggen = eczema_loc_18m___13,
               ecz.current.loc_balleområdet = eczema_loc_18m___14,
               ecz.current.loc_andet = eczema_loc_18m___15,
               ecz.current.loc_øjnene = eczema_loc_18m___16,
               ecz.current.loc_munden = eczema_loc_18m___17,
               ecz.current.loc_underarme = eczema_loc_18m___18,
               ecz.current.loc_overarme = eczema_loc_18m___19,
               ecz.worstperiod_0to2 = ecz_79w___1,
               ecz.worstperiod_3to5 = ecz_79w___2,
               ecz.worstperiod_6to10 = ecz_79w___3,
               ecz.worstperiod_11to18 = ecz_79w___4,
               ecz.worstperiod_19to29 = ecz_79w___5,
               ecz.worstperiod_30to39 = ecz_79w___6,
               ecz.worstperiod_40to49 = ecz_79w___7,
               ecz.worstperiod_50to59 = ecz_79w___8,
               ecz.worstperiod_60to69 = ecz_79w___9,
               ecz.worstperiod_70to79 = ecz_79w___10,
               ecz.worstperiod_NoDiff = ecz_79w___0,
               ecz.worstperiod_DontKnow = ecz_79w___99,
               treat_topicallasttime,
               treat_None = ecz_treat_2___0,
               treat_BinyrebarkSalve = ecz_treat_2___1,
               treat_ElidelorProtopic = ecz_treat_2___2,
               treat_BinyrebarkTablet = ecz_treat_2___3,
               treat_OtherTablet = ecz_treat_2___4,
               treat_DupixentDupilumab = ecz_treat_2___5,
               treat_LightTherapy = ecz_treat_2___6,
               treat_AntibioticTablet = ecz_treat_2___7,
               treat_AntibioticTopical = ecz_treat_2___8,
               treat_DontKnow = ecz_treat_2___99,
               steroid_Group1 = ecz_steroid___1,
               steroid_Group2 = ecz_steroid___2,
               steroid_Group3 = ecz_steroid___3,
               steroid_Group4 = ecz_steroid___4,
               steroid_Protopic = ecz_steroid___5,
               steroid_Elidel = ecz_steroid___6,
               steroid_DontKnow = ecz_steroid___99,
               systemic_Prednisolon = treat_systype___0,
               systemic_Methotrexate = treat_systype___1,
               systemic_Imurel = treat_systype___2,
               systemic_Cellcept = treat_systype___3,
               systemic_Sandimmun = treat_systype___4,
               systemic_Dupilumab = treat_systype___5,
               systemic_Other = treat_systype___6,
               how_often_bath = bath,
               last_bath = bath_last,
               bath.products_None = bath_prod___0,
               bath.products_Soap = bath_prod___1,
               bath.products_Showergel = bath_prod___2,
               bath.products_Oil = bath_prod___3,
               bath.products_Other = bath_prod___4,
               diag.allergy = allergy,
               diag.astma = astma, 
               diag.allergiceyeinfect = astma_2,
               diag.hayfever = rhinit,
               diag.other = other_diseases,
               diag.flg = flg 
      ) %>%
    mutate(BMI = as.numeric(weight)/((as.numeric(height)*0.01)**2)) %>% 
      filter(visit == "01" | grepl("R", record_id)) #also gets controls 
  }

  return(out)
  
}

remove_low_variance <- function(data, threshold, scale = FALSE) {
  # Calculate variance of each row
  row_var <- apply(data, 1, var)
  
  # Find rows with variance below threshold
  low_variance_rows <- which(row_var <= threshold)
  
  # Remove rows with low variance
  filtered_data <- data[-low_variance_rows, ]
  
  return(filtered_data)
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
      warning("WARNING: The following metadata lines are duplicated:/n", 
              paste0(dups, "/n"),
              "These will be collapsed.")
      meta_samples <- meta_samples %>% distinct()
    }
  } else {
    missing_metadata <- sample_ids[!(sample_ids %in% meta_samples$sample)]
    warning("WARNING: The following samples are missing metadata:/n", 
            paste0(missing_metadata, "/n"))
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

getEnsemblGenes <- function(filters = "ensembl_gene_id", values) {
  
  mart <- useMart(biomart = "ENSEMBL_MART_ENSEMBL", 
                  dataset = "hsapiens_gene_ensembl", 
                  host = 'https://www.ensembl.org')
  genes <- biomaRt::getBM(attributes = c("ensembl_gene_id",
                                         "external_gene_name",
                                         "chromosome_name",
                                         "gene_biotype"),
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
  day <- paste0("Day_", gsub(".*_(/d+)_.*", "/1", sample_names))
  
  # Create a dataframe to store the results
  result <- data.frame(row.names = rownames(data))
  
  # Calculate mean for each day and feature
  for (i in 1:length(unique(day))) {
    current_day <- unique(day)[i]
    current_samples <- sample_names[day == current_day]
    result[, as.character(current_day)] <- rowMeans(data[, current_samples, drop = FALSE])
    #result[, as.character(current_day)] <- matrixStats::rowMedians(data[, current_samples, drop = FALSE])
  }
  
  #order colnames
  result <- result[,order(colnames(result))]
  
  return(result[,order(colnames(result))])
}

#Find Complete Cases 

findCompleteCases <- function(samples, methods, skin_types, time_points){
  
  complete_cases <- character(0) #Initialize output vector
  
  for(patient_id in unique(sub("TM-(/d+R*)-.*", "/1", samples))){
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
    names <- gsub(paste0("(RNA|CYTO|NMF|16S|BRACKEN|LIPID)", sep), "", names)
  }
  
  if(isTRUE(remove_condition)){
    names <- gsub(paste0(replace,"(LE|NL|SK).*"), "", names)
  }
  return(names)
}

NormalizeData <- function(data, data_type, remove_low_var=F, var_thresh=NULL){
  #Input should be matrix with samples as columns and features as rows
  if(data_type=="rna"){
    df <- data %>% column_to_rownames("gene") 
    df <- DESeq2::varianceStabilizingTransformation(as.matrix(df))
  }
  
  else if (data_type =="microbiome") {
    #CLR assumes rows should be samples and columns taxa
    df<- t(data) %>% clr() %>% t()
    df<-as.matrix(df)
  }
  
  if(data_type %in% c("rna", "microbiome") & isTRUE(remove_low_var)){
    df <-remove_low_variance(df, var_thresh)
  }
  return(df)
}

runFeatureKmeans <- function(df, n_clust, seed=1){
  
  # Test each condition seperately if multiple conditions
      set.seed(seed)
      k_res <- kmeans(df, centers=n_clust)
      k_clusters <- data.frame(feature = k_res$cluster %>% names,
                               cluster = k_res$cluster %>% as.factor, row.names = NULL) %>%
        left_join(data.frame(df) %>% rownames_to_column("feature"), by = "feature")

      return(k_clusters)
      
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
  sample_day <- sub("([^_]+_){2}([^_]+)_.*", "/2", samples)
  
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

identifyOutliers <- function(df, pcs, sd_thresh){
      #Make a pca 
      mat <- as.matrix(df)
      pca <- prcomp(t(mat))
      res <- pca$x
      
      outliers <- apply(res, 2, function(x) which( abs(x - mean(x)) > (sd_thresh * sd(x)) ))
      
      out <- unlist(outliers[pcs], use.names=T)
      
      return(out)
    }


#' Preprocess the RNA-sequencing Data
#' 
#' This function fixes the sample names and applies 
#' filters for gene_id's, count depth, and gene count thresholds. Also 
#' detects potential outliers with PCA. 
#' 
#' 
#' @param rna A data frame of raw rna counts. The first column 
#' should be called "gene" and contain the gene id's  
#' @param sample_key A data frame of containing the rna_seq_id(the name of the samples
#' from the rna seq pipeline, eg TandemRNA1) and 
#' the corresponding sample_id (e.g. TM-01-08-B-LE)
#'
#' @param include_genes A vector of ensembl gene_ids to include
#' @param excl_samples A vector of samples to exclude 
#' @param thresh include genes with at least *thresh* counts. Used together with 
#' *min_group* argument
#' @param min_group Minimum number of samples a gene should be in above *thresh*
#' @param min_conts Minumum number of counts per sample
#' @param remove_outliers Uses PCA on the vst-transformed data to identify outliers
#' @param outlier_sd_thresh Outliers more than this number of SDs from the mean 
#' on PC1 or PC2 are excluded
#' @return A tibble with the filtered rna-seq data

preprocessRNAseq <- function(data, include_genes=NULL, thresh, 
                             min_group, min_counts, 
                             excl_samples, gene_colname = "gene",
                             remove_outliers,
                             outlier_pcs=0,
                             outlier_sd_thresh=0){
  
  #Ensure gene identifier is the first column
  df <- data %>% relocate(gene_colname, 1)
  
  
  #1. Remove samples if in excl_list
  remove_excl <- colnames(df)[colnames(df) %in% excl_samples]
  df <- df[,!colnames(df) %in% remove_excl]
  
  if(length(remove_excl) > 0 ){
    writeLines(paste0("Removing RNA samples (in exclude list): ", remove_excl))
  }
  
  #2. Filter genes by input list (if provided)
  
  df <- df[df[[gene_colname]] %in% include_genes,]
  
  if(length(include_genes) > 0 ){
    writeLines(paste0("Subsetting genes from included list"))
  }
  
  #3. Remove low abundance or low expressed genes 
  keep <- rowSums(df >= thresh) >= min_group
  if(!sum(keep)==nrow(df)){
    writeLines(paste0("Removed ", nrow(df)-sum(keep), " low abundance genes."))
  }
  df <- df[keep,]
  
  #4. Remove Samples if depth < threshold
  
  remove_depth <- colnames(df[,-1])[colSums(df[,-1]) < min_counts]
  writeLines(paste0("Removing RNA samples (low depth): ", remove_depth))
  df <- df[,!colnames(df) %in% remove_depth]
  
  #5. Remove outliers
  if(isTRUE(remove_outliers)){
    tmp_vst <- DESeq2::vst(as.matrix(df[,-1])) #VST transform
    pca <- prcomp(t(tmp_vst)) #transpose so rows=samples and run PCA
    
    #Get samples where mean >  outlier_sd_thresh SD's away 
    outliers <- apply(pca$x[,1:outlier_pcs], 2, function(x) which( abs(x - mean(x)) > (outlier_sd_thresh * sd(x)) ))
    
    writeLines(paste0("Identified Outliers with PCA: ", names(unlist(outliers))))
    outliers <- gsub("PC[0-9]+/.", "", names(unlist(outliers)))
    
    df <- df[,!colnames(df) %in% outliers]
  }
  
  return(df)  
  
}

  

#' Preprocess 16S data
#' 
#' This function standardizes the 16S sample names, 
#' converts the taxa id's from DNA sequences to ASV numbers,
#' performs threshold filtering of OTU counts, and agglomerates
#' taxa to a specific taxonomic level. 
#'
#' @param ps a phyloseq object 
#' @param taxa A tax table object
#' @param thresh Minimum number of counts a taxa should have in a sample. 
#' Used together with min_group
#' @param min_group If a taxa has less than *thresh* counts in at least *min_group* samples, 
#' it is excluded
#' @param glom_level Taxonomic level to agglomerate by
#' @excl_samples Vector of sample names to exclude from analysis 
#'
#' @return


preprocess16S <- function(data, taxa, thresh, min_group, 
                          excl_samples,
                          remove_outliers, 
                          outlier_pcs=0,
                          outlier_sd_thresh=0){

  #Subset samples
  ps <- phyloseq::prune_samples(!(sample_names(data) %in% excl_samples), data)
  
  # remove taxa if it doesn't have counts above thresh in a 
  # minimal number of samples 
  
  keep <- colSums(as.matrix(otu_table(ps)) >= thresh) >= min_group
  ps <- prune_taxa(keep, ps)
  
  if(isTRUE(remove_outliers)){
    
    tmp <- t(as.matrix(otu_table(ps))) %>% clr()  #transpose and CLR transform (taxa are now rows)
    outliers <- identifyOutliers(df = tmp, pcs = c(1:outlier_pcs), 
                                 sd_thresh = outlier_sd_thresh)
    if(length(outliers)>0){
      tmp <- tmp[,-outliers]
      otu_table(ps) <- t(tmp) #transpoe back so taxa are columns
      
      warning(paste0("Samples removed (Identified As outliers on PCA): ", 
                     names(outliers), "/n"))
    } 
  }
  
  return(ps)
}


preprocessNMFCyto <- function(data, excl_samples=NULL,
                              remove_outliers,
                              outlier_pcs= 2, 
                              outlier_sd_thresh=6, id_colname) {
  
   df <- data
  # Step 1: Remove samples matching the vector of sample names

  if(length(excl_samples) > 0 ){
    
    removed_excl <- df[df[[id_colname]] %in% excl_samples, id_colname]
    
    df <- df[!df[[id_colname]] %in% excl_samples,]
    
    writeLines(paste0("Removing samples (in exclude list): ", removed_excl))
  }
  # Step 2: Remove samples with missing values
  
  if(!nrow(df) == nrow(na.omit(df))){
    writeLines(paste0("Removing ", nrow(df) - nrow(na.omit(df)), " samples with NA values"))
    df <- na.omit(df)
  } 

  if(remove_outliers){
    # Step 3: Scale the df
    scaled_df <- 
      #transpose so cols = samples and rows = nmf proteins
      t(df %>% column_to_rownames(id_colname)) %>% 
      scale() %>% t() #scale and transpose back 
    
    # Step 4: Run PCA on samples
    pca_res <- prcomp(scaled_df)
    
    # Step 5: Identify samples more than 6 SDs away from the mean on any given principal component column
    outliers <- apply(pca_res$x[,1:outlier_pcs], 2, function(x) which( abs(x - mean(x)) > (outlier_sd_thresh * sd(x)) ))
    outliers <- names(unlist(outliers))
    writeLines(paste0("Identified Outliers with PCA: ", outliers))
    outliers <- gsub("PC[0-9]+/.", "", outliers)
    
    # Filter df based on identified outliers
    df <- df[!df[[id_colname]] %in% outliers,]
  }
  
  return(df)
}

preprocessBracken <- function(data, thresh=0, 
                             min_group=0, min_counts=0, 
                             excl_samples = NULL, id_colname = "name",
                             remove_outliers = F,
                             outlier_pcs=2,
                             outlier_sd_thresh=6){
  
  #Ensure gene identifier is the first column
  df <- data %>% relocate(id_colname, 1)
  
  
  #1. Remove samples if in excl_list
  remove_excl <- colnames(df)[colnames(df) %in% excl_samples]
  df <- df[,!colnames(df) %in% remove_excl]
  
  if(length(remove_excl) > 0 ){
    writeLines(paste0("Removing Bracken samples (in exclude list): ", remove_excl))
  }
  
  #2. Remove low abundance or low expressed taxa
  keep <- rowSums(df >= thresh) >= min_group
  if(!sum(keep)==nrow(df)){
    writeLines(paste0("Removed ", nrow(df)-sum(keep), " low abundance taxa."))
  }
  df <- df[keep,]
  
  #3. Remove Samples if depth < threshold
  
  remove_depth <- colnames(df[,-1])[colSums(df[,-1]) < min_counts]
  writeLines(paste0("Removing Bracken samples (low depth): ", remove_depth))
  df <- df[,!colnames(df) %in% remove_depth]
  
  #4. Remove outliers
  
  if(isTRUE(remove_outliers)){
    
    tmp <- df[,-1] %>% clr()  #Taxa should be rows
    outliers <- identifyOutliers(df = tmp, pcs = c(1:outlier_pcs), 
                                 sd_thresh = outlier_sd_thresh)
    if(length(outliers)>0){
      df <- df[,-outliers]
      warning(paste0("Samples removed (Identified As outliers on PCA): ", 
                     names(outliers), "/n"))
    } 
  }
  
  return(df)  
  
}

FilterByCondition <- function(data_list, condition){
  out <- lapply(data_list, function(x){
    df <- x[,grepl(condition, colnames(x))]
  })
  names(out) <- names(data_list)
  return(out)
}

FilterandScale <- function(data_list, days){
  df<- 
  lapply(data_list, function(x) { x[,days]}) %>%
    bind_rows() %>% t() %>% scale() %>% t()

  return(df)
}


run_hclust <- function(data_list, features, n_clust, scale = F){
  
  # Collapse the values by day
  df_daily <- lapply(data_list, calculate_daily_means)
 
  # Concatenate different data types
  df_daily_cat <- 
    df_daily %>% 
    bind_rows() %>% 
    drop_na() 
  
  print(dim(df_daily_cat))
  
  if(isTRUE(scale)){
    #Scale the features
    df_daily_cat <- t(df_daily_cat) %>% scale() %>% t()
    print(dim(df_daily_cat))
  }
  
  df_daily_cat <- df_daily_cat[features,]
  print(dim(df_daily_cat))


  # Calc pearson and cluster
  dist_pearson <- (1-cor(t(df_daily_cat)))/2 #transpose bc pearson is on columns
  clust <- hclust(as.dist(dist_pearson), method = "complete")
  
  return(clust)
  
}

PlotDendogram <- function(dend){
  dend_data <- dendro_data(dend)
  #Labels 
  #labs <- label(dend_data)
  #labs <- labs %>% left_join(df_clusters, by = c("label" = "feature"))
  
  #Plot the Dendogram
  plt_dend <- ggplot(segment(dend_data)) +
    geom_segment(aes(x=x, y=y, xend=xend, yend=yend))+
    theme(axis.line.y=element_blank(),
          axis.ticks.y=element_blank(),
          axis.text.y=element_blank(),
          axis.title.y=element_blank(),
          panel.background=element_rect(fill="white"),
          panel.grid=element_blank(),
          legend.position="none")+
    labs(x="Features")

  
  return(plt_dend)
}

plotGeneBiotypes <- function(ensembl_ids, gene_data, cutoff=5){

  n_genes <- length(ensembl_ids)

  df <- 
    gene_data %>% 
    filter(ensembl_gene_id %in% ensembl_ids) %>%
    group_by(gene_biotype) %>%
    tally() %>%
    filter(n>cutoff)%>%
    mutate(gene_biotype=reorder(gene_biotype, n))
  
   ggplot(df, aes(x=gene_biotype, y = n))+
    geom_bar(stat="identity")+
     labs(x="Gene Biotype",
          y = paste0("/# of Genes (n = ", 
                     format(n_genes, big.mark=","),")"),
          title = "Distribution of Genes by Ensembl Biotype",
          caption = paste0("*Biotypes with less than ", cutoff, " genes
                           in the data are not shown"))+
    scale_y_continuous(labels=scales::comma)+
    theme(axis.text.x = element_text(angle = 45, hjust = 1))+
    coord_flip()

}

preprocessLipids <- function(df, thresh=0, min_group=20, remove_outliers=F,
                            outlier_pcs=c(1,2), outlier_sd_thresh=3, excl_samples=NULL,
                            id_colname="feature"){
  
  # 1. Remove samples if in excl_list
  remove_excl <- colnames(df)[colnames(df) %in% excl_samples]
  df <- df[,!colnames(df) %in% remove_excl]
  
  if(length(remove_excl) > 0 ){
    writeLines(paste0("Removing Lipid samples (in exclude list): ", remove_excl))
  }
  
  #3. Remove lipids with many missing values
  keep <- rowSums(df > thresh) > min_group
  if(!sum(keep)==nrow(df)){
    writeLines(paste0("Removed ", nrow(df)-sum(keep), " low abundance lipid species."))
  }
  df <- df[keep,]
  
  #5. Remove outliers
  if(isTRUE(remove_outliers)){
    df_mat <- df %>% select(!all_of(id_colname)) %>% as.matrix(.)
    
    pca <- prcomp(t(df_mat+0.5), center = T, scale = T) #transpose so rows=samples and run PCA
    
    #Get samples where mean >  outlier_sd_thresh SD's away 
    outliers <- apply(pca$x[,c(1:outlier_pcs)], 2, function(x) which(abs(x - mean(x)) > (outlier_sd_thresh * sd(x)) ))
    
    writeLines(paste0("Identified Outliers with PCA: ", names(unlist(outliers))))
    outliers <- gsub("PC[0-9]+/.", "", names(unlist(outliers)))
    
    df <- df[,!colnames(df) %in% outliers] 
  }
  
  return(df)
}


get_EASI_TLSS_data <- function(meta_sample, type, visits){
  tlss_cats <- c("erythem", "induration", "lichen", "scaling", "skorpe")
  easi_cats <- c("area","eryth", "edema", "excor", "lich")
  easi_regions <- c("head", "trunk", "ue", "le")
  
  idx <-c(tlss = "tlss_.*", 
          tlss_total = "total_tlss", 
          easi = "easi_.*", 
          easi_region = "score_(head|trunk|ue|le)",
          easi_total = "^easi$")
  
  #Extract and format data 
  
  df <- 
    meta_sample %>% 
    filter(skin_type == "LE") %>%
    select(study_id, visit, matches(idx[type])) %>%
    #select(!total_tlss) %>%
    distinct() %>%
    mutate(
      across(contains(type), as.numeric), 
      visit = as.numeric(visit)
    )   
  # Subset visits
  
  df_filt <- df %>% filter(visit %in% visits) 
  
  # Pivot type wider (add prefix if necessary)
  if(type %in% c("tlss_total", "easi_total")){
    df_filt <- 
      df_filt %>% 
      pivot_wider(id_cols = study_id, 
                  names_from = visit, 
                  values_from = matches(idx[type]),
                  names_prefix = paste0(type, "_"))
  } else{
    df_filt <- 
      df_filt %>% 
      pivot_wider(id_cols = study_id, 
                  names_from = visit, 
                  values_from = matches(idx[type]))
  }
  
  if(type == "tlss"){
    col_ord <- c(paste0(type, "_erythema_", visits),
                 paste0(type, "_induration_", visits),
                 paste0(type, "_lichenif_", visits),
                 paste0(type, "_scaling_", visits),
                 paste0(type, "_crusting_", visits))
    
  } else if(type == "tlss_total"){
    col_ord <- c(paste0("tlss_total_", visits))
    
  } else if(type == "easi"){
    
    col_ord <-
      lapply(easi_regions, function(reg){
        col_ord <- c(paste0(type, "_area_", reg, "_" ,visits),
                     paste0(type, "_eryth_", reg, "_" ,visits),
                     paste0(type, "_edema_", reg, "_" ,visits),
                     paste0(type, "_excor_", reg, "_" ,visits),
                     paste0(type, "_lich_", reg, "_" ,visits))
      })
    
    col_ord <- unlist(col_ord)
    
    
  } else if(type == "easi_region"){
    
    col_ord <- c(paste0("score_head_", visits),
                 paste0("score_trunk_", visits),
                 paste0("score_ue_", visits),
                 paste0("score_le_", visits))
    
  } else if(type == "easi_total"){
    col_ord <- c(paste0("easi_total_", visits))
    
  }
  
  out <- df_filt[, c("study_id", col_ord)]
  
  return(out)
  
}


getSignificantFeatures <- function(df, metadata, type, p_thresh=0.05, lfc_thresh=1, return_all_features = F, save_dds=F){
  
  #Filter metadata for the input dataset
  meta <- metadata[colnames(df),]
  
  #Make merged var for testing 
  meta <- meta %>% mutate("type_visit" = paste0(skin_type, "_", visit))
  
  if(type %in% c("rna", "micro", "bracken")){
    dds <- DESeqDataSetFromMatrix(countData = df,
                                  colData = meta[colnames(df),],
                                  design = formula("~ type_visit"))
    dds <- DESeq(dds)
    
    if(isTRUE(save_dds)){
      write_rds(dds, paste0(rds_dir, "/", type, "_DEseq.rds"))
    }
    
    #Compare LE to NL for each visit 
    res <- lapply(unique(meta$visit), function(x){
      
      dds_res <- results(dds, contrast = c("type_visit", paste0("LE_", x), paste0("NL_", x)))
      
      dds_res <- dds_res[order(dds_res$padj),]
      
      out <- data.frame(dds_res) %>% 
        rownames_to_column("feature") %>% 
        mutate(dir = case_when(log2FoldChange > 0 ~ "UP", 
                               log2FoldChange < 0 ~ "DOWN",
                               log2FoldChange == 0 ~ "NC"))
      
      if(isTRUE(return_all_features)){
        return(out)
        
      } else{
        out <- out %>% filter(padj<p_thresh & abs(log2FoldChange)>lfc_thresh)
        return(out)
      }
    })
  }
  
  if(type %in% c("lipid", "cyto", "nmf")){
    
    df_long <- df %>% 
      rownames_to_column("feature") %>%
      pivot_longer(!feature, names_to = "sample", values_to = "conc") %>% 
      left_join(metadata %>% rownames_to_column("sample"), by = "sample") %>%
      select(feature, sample, study_id, visit, skin_type, conc)
    
    res <- lapply(unique(df_long$visit), function(x){
      
      #check for incomplete patients
      incomplete_patients <- df_long %>% 
        filter(visit == x & skin_type %in% c("LE", "NL")) %>%
        group_by(feature, study_id) %>%
        tally() %>% 
        filter(n<2) %>%
        pull(study_id) %>% unique()
      
      if(length(incomplete_patients)>0){
        warning("WARNING!!! Skipping patients: ", 
                paste0(incomplete_patients," "), 
                " due to incomplete data")
      }
      
      wilcox_tests <-
        df_long %>%
        filter(!study_id %in% incomplete_patients & visit == x) %>%
        group_by(feature, study_id) %>%
        mutate(conc = conc + 1) %>% #pseudocount
        #Calculate the diff in lipid between LE and NL for each patient on each day
        reframe("diff_LE_minus_NL" = log2(conc[skin_type=="LE"]) - log2(conc[skin_type=="NL"])) %>% 
        group_by(feature) %>%  #one way t.test to test whether the true diff = 0 
        reframe("t_test" = list(t.test(diff_LE_minus_NL, mu = 0))) %>% 
        mutate(tidy_results = map(t_test, broom::tidy)) %>% 
        unnest(tidy_results) %>% 
        select(-t_test) %>%
        mutate(padj = p.adjust(p.value, method = "BH")) %>%
        arrange(padj) %>% 
        mutate(dir = case_when(estimate > 0 ~ "UP", 
                               estimate < 0 ~ "DOWN",
                               estimate == 0 ~ "NC"))
      
      if(isFALSE(return_all_features)){
        wilcox_tests <- wilcox_tests %>% filter(padj < p_thresh)
      } 
     return(wilcox_tests)
    })
    
  }

  
  names(res) <- paste0("Visit_", unique(meta$visit), "_LEvsNL")
  
  return(res)
}

getVennData <- function(gene_list){
  venn_data <- process_data(Venn(gene_list))
  
  df <- venn_data$regionLabel 
  
  gene_groups <- 
    lapply(df$name, function(x){
      df %>% 
        filter(name%in% x) %>%
        pull(item) %>% unlist()
    })
  
  names(gene_groups) <- df$name
  return(gene_groups)
}

getMsigDB <- function(species = "Homo sapiens", collection = "C5", subcollections){
  require(msigdbr)
  
  db = msigdbr::msigdbr(species, collection, db_species = "HS")
  message(paste0("Importing MsigDatabase: ", collection), "/n")
  message("Possible Subcategories:")
  message(paste0(capture.output(table(db$gs_subcollection)), collapse = "/n"), "/n")
  message("Selected subcategories: ", paste0(subcollections, collapse = ", "))
  
  ## Get Pathway DB of interest
  db = db[db$gs_subcollection %in% subcollections,]
  
}

msigdb_enrichment <- function(pathway_DB, pathways, background_genes, genes_of_interest,
                                       min_genes=25, max_genes=500, overlap_genes=5) {
  # Pre-filter pathways by size
  pathway_sizes <- tapply(pathway_DB$ensembl_gene, pathway_DB$gs_name, length)
  valid_pathways <- names(pathway_sizes)[pathway_sizes >= min_genes & 
                                        pathway_sizes <= max_genes]
  pathways <- intersect(pathways, valid_pathways)
  
  # Pre-compute constants
  k <- length(genes_of_interest)
  total_background <- length(background_genes)
  
  # Initialize results
  results <- vector("list", length(pathways))
  names(results) <- pathways
  
  for (i in seq_along(pathways)) {
    pathway <- pathways[i]
    
    # Get genes in pathway
    pathway_gene_set <- pathway_DB$ensembl_gene[pathway_DB$gs_name == pathway]
    
    # Calculate intersections more efficiently
    genes_in_path_and_BG <- intersect(background_genes, pathway_gene_set)
    m <- length(genes_in_path_and_BG)
    
    genes_of_interest_in_pathway <- intersect(pathway_gene_set, genes_of_interest)
    x <- length(genes_of_interest_in_pathway)
    
    # Skip if overlap is too small
    if (x < overlap_genes) {
      results[[i]] <- NULL
      next
    }
    
    # Compute remaining values
    n <- total_background - m
    
    # Build contingency table and run Fisher's test
    contingency_table <- matrix(c(x, k-x, m-x, n-(k-x)), nrow=2, byrow=TRUE)
    fisher_result <- fisher.test(contingency_table, alternative="greater")
    
    # Create result
    results[[i]] <- data.frame(
      pathway = pathway,
      BG_genes = total_background,
      genes_in_pathway = length(pathway_gene_set),
      genes_in_path_and_BG = m,
      genes_of_interest = k,
      genes_of_interest_in_pathway = x,
      gene_names_in_pathway = paste(genes_of_interest_in_pathway, collapse=","),
      cont_n1 = x,
      cont_n2 = k-x,
      cont_n3 = m-x,
      cont_n4 = n-(k-x),
      CI_95 = paste0(signif(fisher_result$conf.int[1],5),"-",signif(fisher_result$conf.int[2],5)),
      odds_ratio = unname(fisher_result$estimate),
      p_val = fisher_result$p.value
    )
  }
  
  # Remove NULL entries
  results <- results[!sapply(results, is.null)]
  
  return(results)
}


ensemblIDstringToSymbol <- function(ensembl_ids_string, gene_info) {
  # Split the input string into individual Ensembl IDs
  ensembl_ids <- str_split(ensembl_ids_string, ",")[[1]]
  
  # Filter gene_info to keep only matching Ensembl IDs
  matching_genes <- gene_info %>%
    filter(ensembl_gene_id %in% ensembl_ids) %>%
    pull(external_gene_name)
  
  # Join the gene symbols into a single string separated by commas
  gene_symbols_string <- paste(matching_genes, collapse = ",")
  
  return(gene_symbols_string)
}


getLongitFeatures <- function(data_df) {
  # Create pattern definitions in a more structured way
  flare_patterns <- tribble(
    ~pattern_name,                 ~v1,  ~v3,  ~v5,
    "Flare_PersistentEarly_Up",    1,    1,    1,
    "Flare_PersistentEarly_Down",  -1,   -1,   -1,
    "Flare_PersistentMid_Up",     0,    1,    1,
    "Flare_PersistentMid_Down",     0,    -1,    -1,
    "Flare_PersistentLate_Up",   0,    0,   1,
    "Flare_PersistentLate_Down",   0,    0,    -1,
    "Flare_TransientEarly_Up",     1,    0,    0,
    "Flare_TransientEarly_Down",   -1,   0,   0,
    "Flare_TransientMid_Up",       0,    1,    0,
    "Flare_TransientMid_Down",     0,    -1,   0, 
    "Flare_TransientLate_Up",       1,    1,    0,
    "Flare_TransientLate_Down",     -1,    -1,   0

  )
  
  treat_patterns <- tribble(
    ~pattern_name,            ~v5,  ~v6,  ~v8,  ~v10,
    "Treat_SurpressedFast_Up",    1,    0,    0,    0,
    "Treat_SurpressedFast_Down",   -1,    0,    0,    0,
    "Treat_SurpressedSlow_Up",    1,    1,    0,    0,
    "Treat_SurpressedSlow_Up",    1,    1,    1,    0,
    "Treat_SurpressedSlow_Down",   -1,   -1,    0,    0,
    "Treat_SurpressedSlow_Down",   -1,   -1,   -1,    0,
    "Treat_ActivatedFast_Up",     0,    1,    0,    0,
    "Treat_ActivatedFast_Up",     0,    1,    1,    0,
    "Treat_ActivatedFast_Up",     0,    1,    1,    1,
    "Treat_ActivatedFast_Down",     0,   -1,    0,    0,
    "Treat_ActivatedFast_Down",     0,   -1,   -1,    0,
    "Treat_ActivatedFast_Down",     0,   -1,   -1,   -1,
    "Treat_ActivatedSlow_Up",     0,    0,    1,    1,
    "Treat_ActivatedSlow_Up",     0,    0,    0,    1,
    "Treat_ActivatedSlow_Down",     0,    0,   -1,   -1,
    "Treat_ActivatedSlow_Down",     0,    0,   0,   -1,
    "Treat_Unaffected_Up",    1,    1,    1,    1,
    "Treat_Unaffected_Down",   -1,   -1,   -1,   -1, 
    "Treat_Recurring_Up",    1,    0,    1,    1,
    "Treat_Recurring_Down",   -1,   0,   -1,   -1,
    "Treat_Recurring_Up",    1,    0,    0,    1,
    "Treat_Recurring_Down",   -1,   0,   0,   -1,
  )
  
  # Function to match patterns using join operations
  match_flare_patterns <- function(df) {
    df %>%
      select(feature, Visit_01, Visit_03, Visit_05) %>%
      # Join with pattern definitions
      left_join(
        flare_patterns %>% rename(
          Visit_01 = v1, 
          Visit_03 = v3, 
          Visit_05 = v5
        ),
        by = c("Visit_01", "Visit_03", "Visit_05")
      ) %>%
      select(feature, flare_group = pattern_name)
  }
  
  match_treat_patterns <- function(df) {
    df %>%
      select(feature, Visit_05, Visit_06, Visit_08, Visit_10) %>%
      # Join with pattern definitions
      left_join(
        treat_patterns %>% rename(
          Visit_05 = v5,
          Visit_06 = v6, 
          Visit_08 = v8, 
          Visit_10 = v10
        ),
        by = c("Visit_05", "Visit_06", "Visit_08", "Visit_10")
      ) %>%
      select(feature, treat_group = pattern_name)
  }
  
  # Apply pattern matching and combine results
  result <- data_df %>%
    left_join(match_flare_patterns(data_df), by = "feature") %>%
    left_join(match_treat_patterns(data_df), by = "feature") %>%
    # Handle genes that don't match any pattern
    mutate(
      flare_group = if_else(is.na(flare_group), "Flare_Other", flare_group),
      treat_group = if_else(is.na(treat_group), "Treat_Other", treat_group),
    )
  
  return(result)
}

# Generate Article Captions

LatexToWordCaption <- function(caption) {
  # This function recoginizes bold written in latex and changes to 
  # markdown format ** if the output is for word/html
    if (knitr::is_latex_output()) {
    # PDF: keep LaTeX \textbf
    return(caption)
  } else {
    # Word/HTML: convert \textbf{...} to **...**
    caption <- gsub("\\\\textbf\\{([^\\}]*)\\}", "**\\1**", caption)
    # Word/HTML: convert \textsubscript{...} to ~...~
    caption <- gsub("\\\\textsubscript\\{([^}]*)\\}", "~\\1~", caption)
    return(caption)
  }
}

FormatXrefs <- function(str){
  if(knitr::is_latex_output()) {
    ref <- paste0("\\ref{", str,"}", collapse = "")
  } else {
    ref <-paste0("\\@ref(", str,")", collapse = "")
  }
  return(ref)
}

format_pval <- function(p) {
  if (is.na(p)) return(NA)
  if (p < 0.001) {
    return("P < 0.001")
  } else if (p >= 0.001 & p < 0.01) {
    return(sprintf("P = %.3f", p))
  } else if (p >= 0.01 & p < 0.05) {
    return(sprintf("P = %.2f", p))
  } else {
    return(sprintf("P = %.2f", p))
  }
}

generateVenndiagram <- function(de_res, visits, out_dir, out_name, label_size=8, set_size=2, name="", 
                         colors=NULL, fill_alpha=0.5, stroke_size=0.5, legend_text_size = 2, 
                         legend_title_size=2,
                         width = 3, height = 4, dpi = 300) {

    if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  # Filter the data frame for specified visits
  # Group by visit and create a list of features for each visit
  # Convert to a named list using deframe()
  feat_list <- de_res %>%
    filter(visit %in% visits) %>%
    group_by(visit) %>%
    summarise(genes = list(feature), .groups = "drop") %>%
    deframe()
  
  # Use ggVennDiagram to create Venn diagram
  venn <- ggVennDiagram(feat_list, 
                      label_size = label_size,
                      set_size = set_size,
                      edge_size = stroke_size,
                      edge_lty = "solid",
                      label = "count",
                      label_alpha = 0, # Make inner labels transparent
                      set_color = "black") + 
    coord_equal(clip = "off")
  
  # If custom colors are provided, use them
  if (!is.null(colors)) {
    venn <- venn + 
      scale_fill_manual(values = alpha(colors, fill_alpha))
  } else {
    # Otherwise use a nice default color scheme
    venn <- venn + 
      scale_fill_gradient(low = alpha("#F8766D", fill_alpha), 
                          high = alpha("#00BFC4", fill_alpha))
  }
  
  # Convert to ggplot object and format
  final_plot <- ggplotify::as.ggplot(venn) +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, vjust = -0.5, size = 10, face = "bold"),
          plot.margin = margin(5, 5, 5, 5, "mm")) +
    labs(title = name)

  # Save combined plot
  ggsave(
    file.path(out_dir, out_name),
    final_plot,
    width = width,
    height = height,
    dpi = dpi
  )
  message(paste0("Venndiagrams saved to: ", file.path(out_dir, out_name)))
  return(final_plot)
}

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

