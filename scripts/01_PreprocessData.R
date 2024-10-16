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

meta <- importMetadata(path_ad = file_paths[["metadata_ad"]],
                       path_ctl = file_paths[["metadata_ctrl"]])

rna <- importRNA(count_path = file_paths[["rna_counts"]],
                 key_path = file_paths[["rna_key"]])

micro <- import16S(taxa = file_paths[["micro_taxa"]],
                   seqtab = file_paths[["micro_counts"]]) #returns phylo object

cyto <- importCytokine(path = file_paths[["cyto"]])

nmf <- importNMF(path = file_paths[["nmf"]]) 

lipid <- importLipid(file_paths[["lipid"]])

bracken <- importBracken(count_path = file_paths[["bracken"]],
                         key_path = file_paths[["rna_key"]]) #Same IDs as RNA data

genes <- read_delim(file_paths[["gene_list"]])

rna_pools <- read_delim(file_paths[["rna_pools"]])

## Preprocess and Filter  ------------------------------------------------------

rna_preproc <- preprocessRNAseq(data = rna, 
                                include_genes = genes$ensembl_gene_id[genes$gene_biotype %in% 
                                    preprocessing_params[["rna"]]$gene_biotypes],
                                excl_samples = preprocessing_params[["rna"]]$excl_samples,
                                thresh = preprocessing_params[["rna"]]$min_thresh,
                                min_group = preprocessing_params[["rna"]]$min_group,
                                min_counts = preprocessing_params[["rna"]]$min_counts,
                                remove_outliers = preprocessing_params[["rna"]]$remove_outliers,
                                outlier_pcs = preprocessing_params[["rna"]]$outlier_pcs,
                                outlier_sd_thresh = preprocessing_params[["rna"]]$outlier_sd_thresh)


micro_preproc <- preprocess16S(data = micro,
                               excl_samples = preprocessing_params[["micro"]]$excl_samples,
                               thresh = preprocessing_params[["micro"]]$min_thresh, 
                               min_group = preprocessing_params[["micro"]]$min_group, 
                               remove_outliers = preprocessing_params[["micro"]]$remove_outliers,
                               outlier_pcs = preprocessing_params[["micro"]]$outlier_pcs,
                               outlier_sd_thresh = preprocessing_params[["micro"]]$outlier_sd_thresh)

micro_preproc_genus <- tax_glom(micro_preproc, "Genus")

micro_preproc_species <- tax_glom(micro_preproc, "Species")


bracken_preproc <- preprocessBracken(data = bracken,
                                     id_colname = "name",
                                     excl_samples = preprocessing_params[["bracken"]]$excl_samples,
                                     thresh = preprocessing_params[["bracken"]]$min_thresh,
                                     min_group = preprocessing_params[["bracken"]]$min_group,
                                     min_counts = preprocessing_params[["bracken"]]$min_counts,
                                     remove_outliers = preprocessing_params[["bracken"]]$remove_outliers,
                                     outlier_pcs = preprocessing_params[["bracken"]]$outlier_pcs,
                                     outlier_sd_thresh = preprocessing_params[["bracken"]]$outlier_sd_thresh)

nmf_preproc <- preprocessNMFCyto(data = nmf, 
                                 id_colname = "Study_ID",
                                 excl_samples = preprocessing_params[["nmf"]]$excl_samples,
                                 remove_outliers = preprocessing_params[["nmf"]]$remove_outliers,
                                 outlier_pcs = preprocessing_params[["nmf"]]$outlier_pcs,
                                 outlier_sd_thresh = preprocessing_params[["nmf"]]$outlier_sd_thresh)


cyto_preproc <- preprocessNMFCyto(cyto, 
                                  id_colname = "sample",
                                  excl_samples = preprocessing_params[["cyto"]]$excl_samples,
                                  remove_outliers = preprocessing_params[["cyto"]]$remove_outliers,
                                  outlier_pcs = preprocessing_params[["cyto"]]$outlier_pcs,
                                  outlier_sd_thresh = preprocessing_params[["cyto"]]$outlier_sd_thresh)

lipid_preproc <- preprocessLipids(lipid, thresh=0, 
                                  min_group = preprocessing_params[["lipid"]]$min_group,
                                  excl_samples = preprocessing_params[["lipid"]]$excl_samples,
                                  remove_outliers = preprocessing_params[["lipid"]]$remove_outliers,
                                  outlier_pcs = preprocessing_params[["lipid"]]$outlier_pcs,
                                  outlier_sd_thresh = preprocessing_params[["lipid"]]$outlier_sd_thresh)




#Store a list of samples
samples <- c("rna" = colnames(rna_preproc)[!colnames(rna_preproc)=="gene"],
             "microbiome" = sample_names(micro_preproc),
             "cyotokine" = cyto_preproc$sample,
             "nmf" = nmf_preproc$Study_ID,
             "lipid" = colnames(lipid_preproc[!colnames(lipid_preproc)=="feature"]),
             "bracken" = colnames(bracken)[!colnames(bracken) == "name"])


# Format the metadata for easier use
meta_sample <- preprocessMetadata(meta, samples, type = "samples", 
                                  excl_samples = preprocessing_params[["metadata"]]$excl_samples) 

meta_inclusion <- preprocessMetadata(meta, type = "inclusion") #get patient metadata on inclusion

# Add RNA pool metadata 
meta_sample <- 
  meta_sample %>% 
    left_join(rna_pools %>% select(!rna_seq_id), by = c("sample" = "sample_id"), unmatched = "drop")


# Make OTU Tables for 16S data 

micro_preproc_otu <- rownames_to_column(data.frame(otu_table(micro_preproc)), "sample")
micro_preproc_otu_genus <- rownames_to_column(data.frame(otu_table(micro_preproc_genus)), "sample")
micro_preproc_otu_species <- rownames_to_column(data.frame(otu_table(micro_preproc_species)), "sample")

# Extract TLSS, EASI, Itch, POEM data 

tlss_all <- get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "tlss")
tlss_total <- get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "tlss_total")

easi_all <- get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "easi")
easi_regions <- get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "easi_region")
easi_total <- get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "easi_total")

df_itch <- 
  meta_sample %>%
  filter(skin_type == "LE") %>%
  select(study_id, visit, pos_itch) %>%
  distinct() %>%
  pivot_wider(id_cols = study_id, 
              names_from = visit, 
              names_prefix = "itch_",
              values_from = pos_itch) %>% 
  select(study_id, paste0("itch_0", 1:9), "itch_10")


df_poem <- 
  meta_sample %>% 
  filter(visit %in% c("01","10") & skin_type == "LE") %>%
  select(study_id, visit, calc_poem) %>% 
  distinct() %>%
  pivot_wider(id_cols = study_id, 
              names_from = visit,
              values_from = c(calc_poem))

#Calcualte some stats from the metadata
tbl_general<-

meta_inclusion %>%
  select(participant_type, age, gender, BMI, diag.allergy, diag.astma, diag.hayfever, diag.flg,
         moist, moist_time, how_often_bath, last_bath, starts_with("bath.products")) %>%
  pivot_longer(
    starts_with("bath.products"),
    names_to = "bath.products",
    values_to = "value"
  ) %>% 
  filter(value != 0) %>% 
  mutate(bath.products = gsub("bath\\.products_", "", bath.products)) %>% 
  group_by(participant_type, age, gender, BMI, diag.allergy, diag.astma, diag.hayfever, diag.flg,
           moist, moist_time, how_often_bath, last_bath) %>%
  summarize(bath.products = paste(unique(bath.products), collapse = " + "), .groups = 'drop') %>%
  mutate(
    across(any_of(c("gender", "diag.allergy", "diag.astma", "diag.hayfever", "moist", "moist_time", 
             "how_often_bath","last_bath")), ~ as.factor(.))
    ) 
  

tbl_general_out <- arsenal::tableby(participant_type ~ age + gender + BMI + diag.allergy + 
                           diag.astma + diag.hayfever + as.factor(diag.flg) +
                           moist + moist_time + how_often_bath + last_bath,
                           data = tbl_general)


metadata_stats <- as.data.frame(tbl_general_out)

write_csv(tab_dir, "01_metadta_stats.csv")


## Export Cleaned Data ---------------------------------------------------------

write_csv(meta_inclusion, paste0(tab_dir, "01_meta_inclusion.csv"))
write_csv(meta_sample, paste0(tab_dir, "01_metadata_samples.csv"))

write_csv(tlss_all, paste0(tab_dir, "01_df_tlss_region.csv"))
write_csv(tlss_total, paste0(tab_dir, "01_df_tlss_total.csv"))
write_csv(easi_all, paste0(tab_dir, "01_df_easi_all.csv"))
write_csv(easi_regions, paste0(tab_dir, "01_df_easi_region.csv"))
write_csv(easi_total, paste0(tab_dir, "01_df_easi_total.csv"))
write_csv(df_poem, paste0(tab_dir, "01_df_poem.csv"))
write_csv(df_itch, paste0(tab_dir, "01_df_itch.csv"))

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
