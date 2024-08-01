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
##
##  ----------------------------------------------------------------------------


## Setup -----------------------------------------------------------------------

## Clear workspace -------------------------------------------------------------
rm(list = ls())

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

## Check that output directories exist and, if not, create them ----------------

checkOutputDir()

## Input Data ------------------------------------------------------------------


meta <- importMetadata(path_ad = "./metadata/TANDEMMikrobiom_DATA_2024-02-27_1329.csv",
                       path_ctl = "./metadata/TANDEMMikrobiomRASKK-ClinicalDataControls_DATA_2024-04-17_1335.csv")

rna <- importRNA(count_path = "./data/count_matrix.tsv",
                 key_path = "./metadata/rna_sample_key.tsv")

micro <- import16S(taxa = "./generated_data/dada2/taxa-sp.RDS",
                   seqtab = "./generated_data/dada2/seqTab.nochimeras.RDS") #returns phylo object

cyto <- importCytokine(path = "./data/cytokines/Kopi af Result file MSD_Cytokiner.xlsx", 
                           sheet_name = "Results")

nmf <- 
  importNMF(path = "./data/NMF/NMF_Rformatted_CORRECTED.tsv") %>% 
    mutate(across(!Study_ID, as.numeric))

lipid <- importLipid("./data/lipid/A1_Data_Q-VP231011_861-1.xlsx")

bracken <- importBracken("./data/bracken/bac_count_table.csv",
                         "./metadata/rna_sample_key.tsv")

genes <- read_delim("data/20240522_AllGenes.csv")
#genes <- getEnsemblGenes(values = rna$gene) #If you want to generate the genes again

rna_pools <- read_delim("./metadata/rna_index_pools.csv")


## Preprocess and Filter  ------------------------------------------------------

rna_preproc <- preprocessRNAseq(df = rna, 
                                include_genes = genes$ensembl_gene_id[genes$gene_biotype=="protein_coding"],
                                excl_samples = exclude_samples,
                                thresh = rna_minObservations,
                                min_group = rna_smallest_group,
                                min_counts = rna_minCounts,
                                outlier_pcs = 2,
                                outlier_sd_thresh = 5)

micro_preproc <- preprocess16S(ps = micro,
                               thresh = microbiome_minObservations, 
                               min_group = microbiome_smallest_group, 
                               glom_lvl = NULL,
                               remove_outliers = T,
                               outlier_pcs = 2,
                               outlier_sd_thresh = 5)

micro_preproc_genus <- preprocess16S(ps = micro,
                            thresh = microbiome_minObservations, 
                            min_group = microbiome_smallest_group, 
                            glom_lvl = "Genus",
                            remove_outliers = T,
                            outlier_pcs = 2,
                            outlier_sd_thresh = 5)


micro_preproc_species <- preprocess16S(ps = micro,
                                     thresh = microbiome_minObservations, 
                                     min_group = microbiome_smallest_group, 
                                     glom_lvl = "Species",
                                     remove_outliers = T,
                                     outlier_pcs = 2,
                                     outlier_sd_thresh = 5)

bracken_preproc <- preprocessBracken(df = bracken,
                                     id_colname = "name",
                                     thresh = 1000,
                                     min_group = 10,
                                     min_counts = 0,
                                     outlier_pcs = 2,
                                     outlier_sd_thresh = 5,
                                     remove_outliers = T)

nmf_preproc <- preprocessNMFCyto(nmf, excl_samples = exclude_samples,
                                 outlier_pcs = 2,
                                 outlier_sd_thresh = 5,id_colname = "Study_ID")

cyto_preproc <- preprocessNMFCyto(cyto, excl_samples = exclude_samples,
                                  outlier_pcs = 2,
                                  outlier_sd_thresh = 5,id_colname = "sample")

lipid_preproc <- preprocessLipids(lipid, remove_outliers=T,
                                  thresh=0, min_group=500, outlier_sd_thresh=5)



#Store a list of samples
samples <- c("rna" = colnames(rna_preproc)[!colnames(rna_preproc)=="gene"],
             "microbiome" = sample_names(micro_preproc),
             "cyotokine" = cyto_preproc$sample,
             "nmf" = nmf_preproc$Study_ID,
             "lipid" = colnames(lipid_preproc[!colnames(lipid_preproc)=="feature"]),
             "bracken" = colnames(bracken)[!colnames(bracken) == "name"])


# Format the metadata for easier use
meta_sample <- preprocessMetadata(meta, samples, type = "samples", excl_samples = exclude_samples) #get sample metadata (requires sample list)
meta_inclusion <- preprocessMetadata(meta, type = "inclusion") #get patient metadata on inclusion

# Add RNA pool metadata 
meta_sample <- 
  meta_sample %>% 
    left_join(rna_pools %>% select(!rna_seq_id), by = c("sample" = "sample_id"), unmatched = "drop")

# Make OTU Tables for 16S data 


micro_preproc_otu <- rownames_to_column(data.frame(otu_table(micro_preproc)), "sample")
micro_preproc_otu_genus <- rownames_to_column(data.frame(otu_table(micro_preproc_genus)), "sample")
micro_preproc_otu_species <- rownames_to_column(data.frame(otu_table(micro_preproc_species)), "sample")


## Export Cleaned Data ---------------------------------------------------------

write_csv(meta_inclusion, paste0(tab_dir, "01_meta_inclusion.csv"))
write_csv(meta_sample, paste0(tab_dir, "01_metadata_samples.csv"))

write_csv(rna, paste0(tab_dir, "01_rna_counts.csv"))
write_csv(rna_preproc, paste0(tab_dir, "01_rna_preprocessed.csv"))

write_csv(lipid, paste0(tab_dir, "01_lipid_pmol.csv"))
write_csv(lipid_preproc, paste0(tab_dir, "01_lipid_preprocessed.csv"))

write_rds(micro_preproc, paste0(tab_dir, "01_microbiome_preprocessed.rds"))
write_rds(micro_preproc_genus, paste0(tab_dir, "01_microbiome_preprocessed_genus.rds"))
write_rds(micro_preproc_species, paste0(tab_dir, "01_microbiome_preprocessed_species.rds"))


write_csv(micro_preproc_otu, paste0(tab_dir, "01_microbiome_preprocessed_otu.csv"))
write_csv(micro_preproc_otu_genus, paste0(tab_dir, "01_microbiome_preprocessed_otu_Genus.csv"))
write_csv(micro_preproc_otu_species, paste0(tab_dir, "01_microbiome_preprocessed_otu_Species.csv"))

write_csv(bracken,  paste0(tab_dir, "01_bracken.csv"))
write_csv(bracken_preproc,  paste0(tab_dir, "01_bracken_preprocessed.csv"))

write_csv(data.frame(tax_table(micro)) %>% rownames_to_column("ASV"), paste0(tab_dir, "01_microbiome_preprocessed_taxa.csv"))

write_csv(cyto, paste0(tab_dir, "01_cyto.csv"))
write_csv(cyto_preproc, paste0(tab_dir, "01_cyto_preprocessed.csv"))

write_csv(nmf, paste0(tab_dir, "01_nmf.csv"))
write_csv(nmf_preproc, paste0(tab_dir, "01_nmf_preprocessed.csv"))
