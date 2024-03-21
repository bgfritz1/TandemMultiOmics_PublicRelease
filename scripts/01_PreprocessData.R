## ---------------------------------------
##
## Script name: 01_PreprocessData.R
##
## Purpose of script: 
## Basic formatting of RNAseq, 16S, Cytokine, and metadata  
## to give everything consistent names and structure. 
##
## Author: Blaine Fritz
##
## Date Created: 2023-11-28
##
## Email: bgfritz@sund.ku.dk
##
##  ----------------------------------------------------------------------------
##
## Notes:
##   
## REMOVAL OF DUPLICATED SAMPLES:
## The following samples are duplicated and being removed from the analysis 
## until I can figure out why they're duplicated. 
## "TM-12-03-RNA-NL" 
## "TM-30-06-RNA-NL" 
## "TM-32-10-RNA-LE" 
## "TM-33-10-RNA-LE" 
## "TM-40-03-RNA-LE" 
## "TM-36-03-RNA-NL" 
## "TM-01-04-NMF-NL" 
## "TM-01-05-NMF-LE" 
## "TM-13-05-NMF-NL" 
## "TM-17-05-NMF-NL" 
## "TM-41-05-NMF-NL"
##
##  ----------------------------------------------------------------------------


## Setup -----------------------------------------------------------------------

## Clear workspace -------------------------------------------------------------
rm(list = ls())

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

## Check that output directories exist and, if not, create them ----------------

checkOutputDir()

## Import the Data -------------------------------------------------------------



# Metadata 

meta <- importMetadata(path_ad = "./metadata/TANDEMMikrobiom_DATA_2024-02-27_1329.csv",
                       path_ctl = "./metadata/TANDEMMikrobiomRASKK_DATA_2024-02-06_1657.csv")

# RNA-seq 
rna_raw <- read_delim("./data/count_matrix.tsv")
rna_key<- read_delim("./metadata/rna_sample_key.tsv")

# Microbiome 
microbiome_taxa <- read_rds("./generated_data/dada2/taxa-sp.RDS")
microbiome_seqtab <- read_rds("./generated_data/dada2/seqTab.nochimeras.RDS")


# Cytokine
cytokine_raw <- importCytokine(path = "./data/cytokines/Kopi af Result file MSD_Cytokiner.xlsx", 
                                   excel_sheet_name = "Results")

#NMF 
nmf_raw <- read_delim("./data/NMF/NMF_Rformatted.tsv")

#Genes 
genes <- read_delim("./data/20240215_AllGenes_NoSexChromo.csv")

## Format Data Sets ------------------------------------------------------------


# All sample names should have the format: 
# TM-PATIENT_ID-SAMPLEDAY-TYPE(RNA/16S/NMF/CYTOKINE)-SKINTYPE(LE/NL/SK/NS)
# NOTE: SEE BOTTOM OF SCRIPT - MAYBE I WILL REMOVE THE TYPE FROM NAMES

# RNA - Standardize sample names
colnames(rna_raw)[2:ncol(rna_raw)] <- standardizeRNAnames(colnames(rna_raw)[2:ncol(rna_raw)], rna_key)

# 16S

# count data 
microbiome_counts <- microbiome_seqtab
row.names(microbiome_counts) <- standardize16SNames(row.names(microbiome_counts))

# Store 16S as phyloseq object 

ps_microbiome <- phyloseq::phyloseq(otu_table(microbiome_counts, taxa_are_rows = F),
                    tax_table(microbiome_taxa))

#Change DNA seqs to ASV number 

phyloseq::taxa_names(ps_microbiome) <- paste0("ASV", seq(ntaxa(ps_microbiome)))


# Cytokine 

cytokine_clean <- 
  cytokine_raw %>% 
    mutate(sample = standardizeCytokineNMFnames(sample, "CYTO")) %>%
    dplyr::select("target", "sample", "Conc_ProteinCorrected_pg/µg") %>%
    pivot_wider(names_from = target, values_from = "Conc_ProteinCorrected_pg/µg")


# NMF 

nmf_clean <- nmf_raw %>%
  mutate(Study_ID = standardizeCytokineNMFnames(Study_ID, "NMF")) %>%
  dplyr::select(Study_ID, ends_with("_corrected")) %>% 
  mutate(across(where(is.character), ~na_if(., "**"))) # Convert ** (missing samples) to NA
  

# Metadata


all_samples <- c(
  "rna" = colnames(rna_raw)[2:ncol(rna_raw)],
  "microbiome" = rownames(microbiome_counts),
  "cyotokine" = cytokine_clean$sample,
  "nmf" = nmf_clean$Study_ID)


meta_samples <- 
  tibble("sample" = all_samples) %>% 
  separate_wider_delim("sample", 
                       delim = "-", 
                       names = c(NA, "study_id", "visit", "analysis", "skin_type"),
                       cols_remove =F) %>%
  mutate("record_id" = str_extract(sample, "TM-[0-9]+R?-[0-9]+"),
         "study_id" = str_pad(study_id, width = 2, pad = 0, side = "left"), 
          "type" = case_when(
            analysis == "RNA" ~ "biops",
            analysis == "16S" ~ "swab",
            analysis == "CYTO" ~ "tape",
            analysis == "NMF" ~ "tape"
          ))



meta_tlss <- meta_samples %>% 
  filter(skin_type == "LE") %>%
  dplyr::select("record_id", "skin_type") %>%
  left_join(meta %>% dplyr::select(record_id, area, contains("tlss"), total_tlss),
            by = "record_id") %>%
  distinct() %>%
  dplyr::select(!easitlssnrs_complete)

meta_easi <- meta_samples %>% 
  filter(skin_type == "LE") %>%
  dplyr::select("record_id", "skin_type") %>%
  left_join(meta %>% dplyr::select(record_id, area, contains("easi"), paste0("score_", c("ue", "le", "trunk", "head"))),
            by = "record_id") %>%
  distinct() %>%
  dplyr::select(!easitlssnrs_complete)

# Join TLSS with Meta samples 

meta_samples <- 
  meta_samples %>%
  left_join(meta_tlss, by = c("record_id", "skin_type")) %>%
  left_join(meta_easi, by = c("record_id", "skin_type", "area"))  %>%
  mutate(across(where(is.character), toupper)) %>% 
  mutate("sample_noMethod" = gsub(paste0("(", paste(c("RNA","16S", "CYTO", "NMF"), collapse = "|"), ")-"),
                                  "", sample), .after = record_id)

# This is giving a warning because there are samples with duplicate IDs
# Need to figure this our at some point 


# Get Locations

meta_location <- 
  meta %>%
    dplyr::select(record_id,
           #Swabs=======
           swab_loc, #L/R lesional skin swab
           lokalisation_biopsi, # Lesional SWAB!!! location 1-11
           swab_loc_2, #L/R non-lesional skin swab
           lokalisation_biopsi_4, # Non-lesional SWAB!! sampling area 1-11
           #Tapes========
           tape_ve_ho_lesional, # L/R lesional tape-strip 
           tape_lok, # Lesional tape-strip sampling area 1-11
           tape_ve_ho_lesional_2, # L/R non-lesional tape-strip 
           tape_lok_2, # Non-lesional tape-strip sampling area 1-11
           #Biopsy========
           h_ve_2, # L/R lesional biopsy
           lokalisation_biopsi_3, # Lesional biopsy sampling area 1-11
           h_ve,# L/R non-lesional biopsy
           lokalisation_biopsi_2) %>% # Non-lesional biopsy sampling area 1-11
  rename(swab_LE_side = swab_loc,
         swab_LE_location = lokalisation_biopsi,
         swab_NL_side = swab_loc_2,
         swab_NL_location = lokalisation_biopsi_4,
         tape_LE_side = tape_ve_ho_lesional,
         tape_LE_location = tape_lok,
         tape_NL_side = tape_ve_ho_lesional_2,
         tape_NL_location = tape_lok_2,
         biops_LE_side = h_ve_2,
         biops_LE_location = lokalisation_biopsi_3,
         biops_NL_side = h_ve,
         biops_NL_location = lokalisation_biopsi_2) %>% 
  pivot_longer(!record_id, names_sep = "_", names_to = c("type", "skin_type", "variable")) %>%
  pivot_wider(names_from = "variable") %>%
  filter(!(is.na(side)&is.na(location)))


## Pre-filtering Data Sets if necessary ----------------------------------------

#16S

filterMicrobiome <- function(ps, thresh, min_group, glom_lvl=NULL, excl_samples=NULL){
  
  # Remove low abundance taxa  
  print(paste0("Removing Low-Abundance Taxa")) 

  keep <- colSums(as.matrix(otu_table(ps)) >= thresh) >= min_group

  ps_abundfilt <- prune_taxa(keep, ps)
  
  print(paste0("Taxa Removed: ", ntaxa(ps) - ntaxa(ps_abundfilt)))
  print(paste0("Taxa Remaining: ", ntaxa(ps_abundfilt)))
  
  if(!is.null(glom_lvl)){
    print(paste0("Agglomerating Taxa at the ", glom_lvl, " level."))
    ps_glom <- tax_glom(ps_abundfilt, taxrank = glom_lvl)
  }
}

filterRNA <- function(rna, thresh, min_group, min_counts, excl_samples = NULL, filter_sex=F){
  # Expression Filter
  keep <- rowSums(rna >= thresh) >= min_group
  out <- rna[keep,]
  
  #Depth filter - counts less than
  keep <- colSums(out[,2:ncol(out)]) > min_counts
  keep_samples <- colnames(out[,2:ncol(out)])[keep]
  out <- out[, c("gene", keep_samples)]
  
  #Filter genes on sex chromosomes?
  if(filter_sex){
    out <- out[out$gene %in% genes$ensembl_gene_id,]
  }
  
  return(out)
}


ps_filter <- filterMicrobiome(ps = ps_microbiome, thresh = microbiome_minObservations, 
                              min_group = microbiome_smallest_group, 
                              glom_lvl = micobiome_summarylevel)

rna_filter <- filterRNA(rna_raw, thresh = rna_minObservations, min_group = rna_smallest_group,
                        min_counts = rna_minCounts,
                        filter_sex = rna_filterXY)



#===============================================================================
# I'm gonna try to make the sample names all the same and also
# remove "-" as the delimiter, since the data frames don't really like that 
# in the future

fixNames <- function(sample_names){
  names <- gsub("(RNA|CYTO|NMF|16S)-", "", sample_names)
  names <- gsub("-", "_", names)
  return(names)
}

colnames(rna_filter) <- fixNames(colnames(rna_filter))
cytokine_clean$sample <- fixNames(cytokine_clean$sample)
sample_names(ps_microbiome) <- fixNames(sample_names(ps_microbiome))
sample_names(ps_filter) <- fixNames(sample_names(ps_filter))
nmf_clean$Study_ID <- fixNames(nmf_clean$Study_ID)
meta_samples$sample_noMethod <- fixNames(meta_samples$sample_noMethod)

#===============================================================================


## Export Cleaned Data ----------------------------------------------------------


write_csv(meta, paste0(tab_dir, "01_meta_clean.csv"))
write_csv(rna_filter, paste0(tab_dir, "01_rna_filter.csv"))
write_rds(ps_microbiome, paste0(rds_dir, "01_microbiome_ps.rds"))
write_rds(ps_filter, paste0(rds_dir, "01_microbiome_filter_ps.rds"))
write_csv(cytokine_clean, paste0(tab_dir, "01_cytokine_clean.csv"))
write_csv(nmf_clean, paste0(tab_dir, "01_nmf_clean.csv"))
write_csv(meta, paste0(tab_dir, "01_meta_patients.csv"))
write_csv(meta_samples, paste0(tab_dir, "01_meta_samples.csv"))
write_csv(meta_location, paste0(tab_dir, "01_meta_location.csv"))



