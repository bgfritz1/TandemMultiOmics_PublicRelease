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
##
##  ----------------------------------------------------------------------------


## Setup -----------------------------------------------------------------------

## Clear workspace -------------------------------------------------------------
rm(list = ls())

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

## Check that output directories exist and, if not, create them ----------------

checkOutputDir()


## REMOVAL OF DUPLICATED SAMPLES:
## The following samples are duplicated and being removed from the analysis 
## until I can figure out why they're duplicated. 

exclude_samples<-c("TM_12_03_RNA_NL",
                   "TM_30_06_RNA_NL",
                   "TM_32_10_RNA_LE",
                   "TM_33_10_RNA_LE",
                   "TM_40_03_RNA_LE",
                   "TM_36_03_RNA_NL",
                   "TM_01_04_NMF_NL", 
                   "TM_01_05_NMF_LE",
                   "TM_13_05_NMF_NL",
                   "TM_17_05_NMF_NL",
                   "TM_41_05_NMF_NL")

## Input Data ------------------------------------------------------------------


meta <- importMetadata(path_ad = "./metadata/TANDEMMikrobiom_DATA_2024-02-27_1329.csv",
                       path_ctl = "./metadata/TANDEMMikrobiomRASKK_DATA_2024-02-06_1657.csv")

rna <- importRNA(count_path = "./data/count_matrix.tsv",
                 key_path = "./metadata/rna_sample_key.tsv")

micro <- import16S(taxa = "./generated_data/dada2/taxa-sp.RDS",
                   seqtab = "./generated_data/dada2/seqTab.nochimeras.RDS") #returns phylo object

cyto <- importCytokine(path = "./data/cytokines/Kopi af Result file MSD_Cytokiner.xlsx", 
                           sheet_name = "Results")

nmf <- importNMF(path = "./data/NMF/NMF_Rformatted.tsv")

genes <- read_delim("./data/20240215_AllGenes_NoSexChromo.csv") #Excludes genes on sex chromosomes

#Store a list of samples
samples <- c("rna" = colnames(rna)[2:ncol(rna)],
             "microbiome" = phyloseq::sample_names(micro),
             "cyotokine" = cyto$sample,
             "nmf" = nmf$Study_ID)

# Format the metadata for easier use
meta_sample <- preprocessMetadata(meta, samples)

## Preprocess and Filter  ------------------------------------------------------

rna_preproc <- preprocessRNAseq(rna = rna, 
                                excl_samples = exclude_samples,
                                include_genes = genes$ensembl_gene_id,
                                thresh = rna_minObservations,
                                min_group = rna_smallest_group,
                                min_counts = rna_minCounts)


micro_preproc_genus <- preprocess16S(ps = micro,
                            thresh = microbiome_minObservations, 
                            min_group = microbiome_smallest_group, 
                            glom_lvl = "Genus")

micro_preproc_species <- preprocess16S(ps = micro,
                                     thresh = microbiome_minObservations, 
                                     min_group = microbiome_smallest_group, 
                                     glom_lvl = "Species")

nmf_preproc <- subset(nmf, !(Study_ID %in% exclude_samples)) #Remove Duplicated Samples

# No preprocessing of the cytokine data for now

## Clean up for export, when necessary ----------------------------------------- 


## Export Cleaned Data ---------------------------------------------------------

write_csv(meta_sample, paste0(tab_dir, "01_metadata_samples.csv"))
write_csv(rna, paste0(tab_dir, "01_rna_counts.csv"))
write_csv(rna_preproc, paste0(tab_dir, "01_rna_preprocessed.csv"))
write_rds(micro_preproc_genus, paste0(tab_dir, "01_microbiome_preprocessed_genus.rds"))
write_rds(micro_preproc_species, paste0(tab_dir, "01_microbiome_preprocessed_species.rds"))
write_csv(rownames_to_column(data.frame(otu_table(micro_preproc_genus)), "sample"), 
          paste0(tab_dir, "01_microbiome_preprocessed_otu_Genus.csv"))
write_csv(rownames_to_column(data.frame(otu_table(micro_preproc_species)), "sample"), 
          paste0(tab_dir, "01_microbiome_preprocessed_otu_Species.csv"))
write_csv(data.frame(tax_table(micro)), paste0(tab_dir, "01_microbiome_preprocessed_taxa.csv"))
write_csv(cyto, paste0(tab_dir, "01_cyto.csv"))
write_csv(nmf_preproc, paste0(tab_dir, "01_nmf_preprocessed.csv"))



