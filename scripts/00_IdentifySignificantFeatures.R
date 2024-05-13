## ---------------------------------------
##
## Script name: 00_IdentifySignificantFeatures.R
##
## Purpose of script:
## This script will identify the features in each 
## method, which are significantly changing over 
## flare or treatment. 
##
## Author: Blaine Fritz
##
## Date Created: 2024-04-30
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

## ----------------------------------------

# Import data ------------------------------------------------------------------

rna <- read_delim(paste0(tab_dir, "01_rna_preprocessed.csv")) %>% 
  column_to_rownames("gene")

micro <- microbiome <- 
  read_delim(paste0(tab_dir, "01_microbiome_preprocessed_otu.csv")) %>%
  column_to_rownames("sample") %>%
  t() #for clustering, columns should be samples

nmf <- 
  read_delim(paste0(tab_dir, "01_nmf_preprocessed.csv")) %>%
  column_to_rownames("Study_ID") %>%
  t() #for clustering, columns should be samples

cyto <- read_delim(paste0(tab_dir, "01_cyto_preprocessed.csv")) %>%
  column_to_rownames("sample") %>%
  t() #for clustering, columns should be samples

meta <- 
  read_delim(paste0(tab_dir, "01_metadata_samples.csv")) %>%
  column_to_rownames("sample") %>%
  mutate(visit = as.numeric(visit))


#-------------------------------------------------------------------------------
# Subset Data - LE 
#-------------------------------------------------------------------------------

rna_flare <- rna[,rownames(meta)[meta$analysis == "RNA" & meta$study_period == "flare" & meta$skin_type == "LE"]]
rna_treat <- rna[,rownames(meta)[meta$analysis == "RNA" & meta$study_period == "treatment" & meta$skin_type == "LE"]]
micro_flare <-  micro[,rownames(meta)[meta$analysis == "16S" & meta$study_period == "flare" & meta$skin_type == "LE"]]
micro_treat <-  micro[,rownames(meta)[meta$analysis == "16S" & meta$study_period == "treatment" & meta$skin_type == "LE"]]
cyto_flare <- cyto[,rownames(meta)[meta$analysis == "CYTO" & meta$study_period == "flare" & meta$skin_type == "LE"]]
cyto_treat <- cyto[,rownames(meta)[meta$analysis == "CYTO" & meta$study_period == "treatment" & meta$skin_type == "LE"]]
nmf_flare <- nmf[,rownames(meta)[meta$analysis == "NMF" & meta$study_period == "flare" & meta$skin_type == "LE"]]
nmf_treat <- nmf[,rownames(meta)[meta$analysis == "NMF" & meta$study_period == "treatment" & meta$skin_type == "LE"]]

#-------------------------------------------------------------------------------
# Get significant features RNA
#-------------------------------------------------------------------------------

getSignificantRNA16Sfeatures<-function(rna, metadata, form, contrast, p_thresh=0.05){

  
  # Maybe DREAM/LIMMA approach can be useful, becase it allows for
  # random effects, but seems like it takes a long
  # time to run on 40k genes - need to filter (maybe protein coding)
  # NOTE: PARALLEL DOESNT WORK IN R STUDIO - Needs to source from R terminal

  # require("BiocParallel")
  # require("variancePartition")
  # require("edgeR")
  # 
  # dge <- edgeR::DGEList(rna)
  # dge <- edgeR::calcNormFactors(dge)
  # 
  # # Using Dream/Limma https://bioconductor.org/packages/release/bioc/vignettes/variancePartition/inst/doc/dream.html
  # # Specify parallel processing parameters
  # # this is used implicitly by dream() to run in parallel
  # param <- BiocParallel::SnowParam(8, "SOCK", progressbar = TRUE)
  # 
  # # estimate weights using linear mixed model of dream
  # vobjDream <- variancePartition::voomWithDreamWeights(dge, form, metadata, BPPARAM = param)
  # 
  # 
  # # Fit the dream model on each gene
  # fitmm <- dream(vobjDream, form, metadata)
  # fitmm <- eBayes(fitmm)
  
  require(DESeq2)

  dds <- DESeqDataSetFromMatrix(countData = rna,
                                colData = metadata,
                                design = formula(form))
  dds <- DESeq(dds)

  if(length(contrast)>1){
    res <- results(dds, contrast = contrast)
  } else if(length(contrast)==1)
    res <- results(dds, name = contrast)
    else if(is.null(contrast)){
      return(dds)
    }

  resOrdered <- res[order(res$pvalue),] #order by p-value
  resSig <- subset(resOrdered, padj < p_thresh) #subset to padj thresh

  return(resSig)
}

# Run RNA-seq on the flare and treatment data 

rna_flare_deseq <-
getSignificantRNA16Sfeatures(rna_flare,
                          meta[colnames(rna_flare),],
                          form = "~ visit",
                          contrast = "visit") 

write_rds(rna_flare_deseq, "./scratch/rna_flare_deseq.rds")

rna_flare_deseq  <- read_rds("./scratch/rna_flare_deseq.rds") #Store to save time 

rna_treat_deseq <-
  getSignificantRNA16Sfeatures(rna_treat,
                            meta[colnames(rna_treat),],
                            form = "~ visit",
                            contrast = "visit")

write_rds(rna_treat_deseq, "./scratch/rna_treat_deseq.rds")

rna_treat_deseq  <- read_rds("./scratch/rna_treat_deseq.rds") #Store to save time 

#Full model dds
# rna_full_deseq<-
# getSignificantRNAfeatures(rna[,colnames(rna)[!grepl("SK", colnames(rna))]], meta[colnames(rna)[!grepl("SK", colnames(rna))],], 
#                           form = ~visit*study_period*skin_type,
#                           contrast = NULL)
# 
# write_rds(rna_full_deseq, "./scratch/rna_full_deseq.rds")

rna_full_deseq  <- read_rds("./scratch/rna_full_deseq.rds") #Store to save time 


rna_sig_features_flare  <- row.names(rna_flare_deseq) 
rna_sig_features_treat  <- row.names(rna_treat_deseq) 


#-------------------------------------------------------------------------------
# Get significant features 16S
#-------------------------------------------------------------------------------

micro_flare_deseq <- 
 getSignificantRNA16Sfeatures(micro_flare, 
                           meta[colnames(micro_flare),], 
                           form = "~ visit",
                           contrast = c("visit"))
                           
micro_treat_deseq <- 
  getSignificantRNA16Sfeatures(micro_treat, 
                               meta[colnames(micro_treat),], 
                               form = "~ visit",
                               contrast = "visit")

micro_sig_features_flare  <- row.names(micro_flare_deseq) 
micro_sig_features_treat  <- row.names(micro_treat_deseq) 

#-------------------------------------------------------------------------------
# Get significant features - Cytokines
#-------------------------------------------------------------------------------

getSignificantFeatures <- function(df, meta, type = c("cyto", "nmf")){
  
  df_long <- 
    data.frame(df) %>% 
    rownames_to_column("name") %>% 
    pivot_longer(cols = -name, names_to = "sample", 
                 values_to = "value") %>%
    left_join(meta %>% rownames_to_column("sample"), by = "sample")
  
  if(type=="cyto"){
    df_long_mixedmod <- 
      df_long %>% 
      nest_by(name) %>%
      mutate(mod = list(lm(value ~ visit, data = data))) %>% 
      reframe(broom::tidy(mod, conf.int=TRUE)) %>%
      filter(grepl("visit", term))
    
  } else if(type=="nmf"){
    df_long_mixedmod <- 
      df_long %>% 
      nest_by(name) %>%
      mutate(mod = list(lm(value ~ visit, data = data))) %>% 
      reframe(broom::tidy(mod, conf.int=TRUE)) %>%
      filter(grepl("visit", term))
  }


}

cyto_lmer_flare <- getSignificantFeatures(scale(cyto_flare), meta[colnames(cyto_flare),], type = "cyto") 

cyto_lmer_treat <- getSignificantFeatures(scale(cyto_treat), meta[colnames(cyto_treat),], type = "cyto")
  
cyto_sig_features_flare <- 
  cyto_lmer_flare %>%
  filter(p.value < 0.05) %>% 
  pull(name)

cyto_sig_features_treat <- 
  cyto_lmer_treat %>%
  filter(p.value < 0.05) %>% 
  pull(name)


#-------------------------------------------------------------------------------
# Get significant features - NMF
#-------------------------------------------------------------------------------

nmf_lmer_flare <- getSignificantFeatures(scale(nmf_flare), meta[colnames(nmf_flare),], type = "nmf") 
nmf_lmer_treat <- getSignificantFeatures(scale(nmf_treat), meta[colnames(nmf_treat),], type = "nmf") 


#Nothing significant for nmf, but makes sense from plot 

nmf_plt <- 
data.frame(nmf) %>% 
  rownames_to_column("name") %>%
  pivot_longer(cols = -name, values_to = "conc", names_to = "sample") %>%
  left_join(meta %>% rownames_to_column("sample"), by = "sample") %>% 
  filter(study_period == "flare" & skin_type  == "LE") %>%
  ggplot(aes(x=visit, y = conc, group = visit))+
  geom_boxplot(width = 0.5, outlier.shape = NA)+
  geom_jitter(width=0.1, height = 0)+
  facet_wrap(~name, scales = "free_y")

nmf_plt

#

nmf_sig_features_flare <- 
  nmf_lmer_flare %>%
  filter(p.value < 0.05) %>% 
  pull(name)

nmf_sig_features_treat <- 
  nmf_lmer_treat %>%
  filter(p.value < 0.05) %>% 
  pull(name)

#-------------------------------------------------------------------------------
# Write out significant features
#-------------------------------------------------------------------------------

sig_features <- list(
  "rna_flare" = rna_sig_features_flare,
  "micro_flare" = micro_sig_features_flare,
  "nmf_fare" = nmf_sig_features_flare,
  "cyto_flare" = cyto_sig_features_flare,
  "rna_treat" = rna_sig_features_treat,
  "micro_treat" = micro_sig_features_treat,
  "nmf_fare" = nmf_sig_features_treat,
  "cyto_treat" = cyto_sig_features_treat
) 

makeFeatureDf <- function(feature_list){
  group_ids <- unlist(lapply(names(feature_list), function(x) rep(x, length(feature_list[[x]]))))
  feature_ids <- unlist(feature_list)
  df <-tibble(group = group_ids, feature = feature_ids)
  
  return(df)
  
}


out <- makeFeatureDf(sig_features) %>% separate_wider_delim(cols = group, delim = "_",
                                                            names = c("group", "study_period"))
out %>% group_by(study_period, group) %>% tally()

write_csv(out, paste0(tab_dir, "00_significant_features.csv"))