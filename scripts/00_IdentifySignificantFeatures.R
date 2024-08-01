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

micro <-  
  read_delim(paste0(tab_dir, "01_microbiome_preprocessed_otu_Genus.csv")) %>%
  column_to_rownames("sample") %>%
  t() #for clustering, columns should be samples

lipid <- 
  read_delim(paste0(tab_dir, "01_lipid_preprocessed.csv")) %>%
  column_to_rownames("feature") #Columns already samples

nmf <- 
  read_delim(paste0(tab_dir, "01_nmf_preprocessed.csv")) %>%
  column_to_rownames("Study_ID") %>%
  t() #for clustering, columns should be samples

cyto <- read_delim(paste0(tab_dir, "01_cyto_preprocessed.csv")) %>%
  column_to_rownames("sample") %>%
  t() #for clustering, columns should be samples

bracken <- read_delim(paste0(tab_dir, "01_bracken_preprocessed.csv")) %>%
  column_to_rownames("name")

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

lipid_flare <- lipid[,rownames(meta)[meta$analysis == "LIPID" & meta$study_period == "flare" & meta$skin_type == "LE"]]
lipid_treat <- lipid[,rownames(meta)[meta$analysis == "LIPID" & meta$study_period == "treatment" & meta$skin_type == "LE"]]

bracken_flare <- bracken[,rownames(meta)[meta$analysis == "BRACKEN" & meta$study_period == "flare" & meta$skin_type == "LE"]]
bracken_treat <- bracken[,rownames(meta)[meta$analysis == "BRACKEN" & meta$study_period == "treatment" & meta$skin_type == "LE"]]

#-------------------------------------------------------------------------------
# Get significant features RNA
#-------------------------------------------------------------------------------

getSignificantRNA16Sfeatures<-function(rna, metadata, form, contrast=NULL, p_thresh=0.05, block=NULL, method = c("limma")){

  if(any(colnames(rna)!=rownames(metadata))){
    stop("ERROR! - colnames need to match rownames of metadata")
  }
  if(method == "dream"){
    
  
  # Option 1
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
  
  } else if (method == "limma"){
    
  
  
  # Option2 LIMM/VOOM/EdgeR
  
  # dge <- edgeR::DGEList(rna)
  # dge <- edgeR::calcNormFactors(dge)
  # 
   design.matrix <- model.matrix(formula(form), data = metadata)

  fit <- edgeR::voomLmFit(rna, design.matrix, block = block, plot = T)
  fit2 <- limma::eBayes(fit)
  
  results <- 
    limma::topTable(fit2, coef = 2, number = Inf) %>% 
    mutate("de" = adj.P.Val<0.05)%>%
    rownames_to_column("feature")
  
  
  
  return(results)
  } else if (method == "deseq"){
    
  # Option 3 - DESeq2
  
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
  #resSig <- subset(resOrdered, padj < p_thresh) #subset to padj thresh

  out <- 
  data.frame(resOrdered) %>% 
    mutate("de" = padj<0.05) %>%
    rownames_to_column("feature")
  
  return(out)
  }
}


summarizeDiffExp <- function(list, type){
  data_sets <- names(list)
  
  if(type %in% c("rna/micro")){
    
  
  lapply(data_sets, function(x){
    n_features <- nrow(list[[x]])
    n_sig <- 
      list[[x]] %>% 
      select(matches("adj.P.Val|padj")) %>%
      drop_na() %>% pull()
    n_sig <- sum(n_sig<0.05)
    
    df <-  data.frame("data_set"=x, 
                      "n_features" = n_features, 
                      "n_sig" = n_sig)
  }) %>% bind_rows()
    
  } else if (type %in% c("nmf/cyto")){
    
    lapply(data_sets, function(x){
      n_features <- nrow(list[[x]])
      n_sig <- sum(list[[x]]$de)
      
      data.frame("data_set"=x, 
                 "n_features" = n_features, 
                 "n_sig" = n_sig)
    }) %>% bind_rows()
  }

}



# Run RNA-seq on the flare and treatment data ----------------------------------

diff_features_res <- list(
  

rna_flare_limma = getSignificantRNA16Sfeatures(rna_flare,
                                          meta[colnames(rna_flare),],
                                          form = "~ visit",
                                          method = "limma"),

rna_flare_limmablock = getSignificantRNA16Sfeatures(rna_flare,
                                                meta[colnames(rna_flare),],
                                                form = "~ visit",
                                                method = "limma",
                                                block = meta[colnames(rna_flare),]$study_id),

rna_flare_deseq = getSignificantRNA16Sfeatures(rna_flare,
                                                meta[colnames(rna_flare),],
                                                form = "~ visit + pool",
                                                contrast = "visit",
                                                method = "deseq"),

rna_treat_limma = getSignificantRNA16Sfeatures(rna_treat,
                                                meta[colnames(rna_treat),],
                                                form = "~ visit",
                                                method = "limma"),

rna_treat_limmaBlock = getSignificantRNA16Sfeatures(rna_treat,
                                                      meta[colnames(rna_treat),],
                                                      form = "~ visit",
                                                      method = "limma",
                                                      block = meta[colnames(rna_treat),]$study_id),

rna_treat_deseq = getSignificantRNA16Sfeatures(rna_treat,
                                                meta[colnames(rna_treat),],
                                                form = "~ visit",
                                                contrast = "visit",
                                                method = "deseq"),

micro_flare_limma = getSignificantRNA16Sfeatures(micro_flare,
                                                meta[colnames(micro_flare),],
                                                form = "~ visit",
                                                method = "limma"),

micro_flare_limmaBlock = getSignificantRNA16Sfeatures(micro_flare,
                                                      meta[colnames(micro_flare),],
                                                      form = "~ visit",
                                                      method = "limma",
                                                      block = meta[colnames(micro_flare),]$study_id),

micro_flare_deseq = getSignificantRNA16Sfeatures(micro_flare,
                                                meta[colnames(micro_flare),],
                                                form = "~ visit",
                                                contrast = "visit",
                                                method = "deseq"),

micro_treat_limma = getSignificantRNA16Sfeatures(micro_treat,
                                                meta[colnames(micro_treat),],
                                                form = "~ visit",
                                                method = "limma"),

micro_treat_limmaBlock = getSignificantRNA16Sfeatures(micro_treat,
                                                      meta[colnames(micro_treat),],
                                                      form = "~ visit",
                                                      method = "limma",
                                                      block = meta[colnames(micro_treat),]$study_id),

micro_treat_deseq = getSignificantRNA16Sfeatures(micro_treat,
                                                meta[colnames(micro_treat),],
                                                form = "~ visit",
                                                contrast = "visit",
                                                method = "deseq"),

lipid_flare_limmaBlock = getSignificantRNA16Sfeatures(lipid_flare,
                                                      meta[colnames(lipid_flare),],
                                                      form = "~ visit",
                                                      method = "limma",
                                                      block = meta[colnames(lipid_flare),]$study_id),

lipid_treat_limmaBlock = getSignificantRNA16Sfeatures(lipid_treat,
                                                      meta[colnames(lipid_treat),],
                                                      form = "~ visit",
                                                      method = "limma",
                                                      block = meta[colnames(lipid_treat),]$study_id),
bracken_flare_limma = getSignificantRNA16Sfeatures(bracken_flare,
                                               meta[colnames(bracken_flare),],
                                               form = "~ visit",
                                               method = "limma"),

bracken_flare_limmablock = getSignificantRNA16Sfeatures(bracken_flare,
                                                    meta[colnames(bracken_flare),],
                                                    form = "~ visit",
                                                    method = "limma",
                                                    block = meta[colnames(bracken_flare),]$study_id),

bracken_flare_deseq = getSignificantRNA16Sfeatures(bracken_flare,
                                               meta[colnames(bracken_flare),],
                                               form = "~ visit",
                                               contrast = "visit",
                                               method = "deseq"),

bracken_treat_limma = getSignificantRNA16Sfeatures(bracken_treat,
                                               meta[colnames(bracken_treat),],
                                               form = "~ visit",
                                               method = "limma"),

bracken_treat_limmaBlock = getSignificantRNA16Sfeatures(bracken_treat,
                                                    meta[colnames(bracken_treat),],
                                                    form = "~ visit",
                                                    method = "limma",
                                                    block = meta[colnames(bracken_treat),]$study_id),

bracken_treat_deseq = getSignificantRNA16Sfeatures(bracken_treat,
                                               meta[colnames(bracken_treat),],
                                               form = "~ visit",
                                               contrast = "visit",
                                               method = "deseq")

)




diff_features_res_summary <- summarizeDiffExp(diff_features_res, type = "rna/micro")





#-------------------------------------------------------------------------------
# Get significant features - Cytokines and NMF 
#-------------------------------------------------------------------------------

getSignificantFeaturesCytoNMF <- function(df, meta, type = c("cyto", "nmf", "lipid"), method = c("lm")){
  
  df_long <- 
    data.frame(df) %>% 
    rownames_to_column("name") %>% 
    pivot_longer(cols = -name, names_to = "sample", 
                 values_to = "value") %>%
    left_join(meta %>% rownames_to_column("sample"), by = "sample")
  
  if(method == "lm"){
  
    df_long_lm <- 
      df_long %>% 
      nest_by(name) %>%
      mutate(mod = list(lm(log2(value+0.5) ~ visit, data = data))) %>% 
      reframe(broom::tidy(mod, conf.int=TRUE)) %>%
      filter(grepl("visit", term)) %>% 
      mutate("de" = p.value < 0.05)
  } else if (method == "lmer"){
    require(lme4)
    
    df_long_lmer <- 
      df_long %>% 
      nest_by(name) %>%
      mutate(mod = list(lmerTest::lmer(log2(value+0.5) ~ visit + (1|study_id), data = data))) %>% 
      reframe(broom.mixed::tidy(mod, conf.int=TRUE)) %>%
      filter(grepl("visit", term)) %>%
      mutate("de" = p.value < 0.05)
  }
  
}

cytoNMF_diff <-list(
cyto_flare_lm = getSignificantFeaturesCytoNMF(cyto_flare, meta[colnames(cyto_flare),], method = "lm"), 
cyto_flare_lmer = getSignificantFeaturesCytoNMF(cyto_flare, meta[colnames(cyto_flare),], method = "lmer"),
cyto_treat_lm = getSignificantFeaturesCytoNMF(cyto_treat, meta[colnames(cyto_treat),], method = "lm"), 
cyto_treat_lmer = getSignificantFeaturesCytoNMF(cyto_treat, meta[colnames(cyto_treat),], method = "lmer"),
nmf_flare_lme = getSignificantFeaturesCytoNMF(nmf_flare, meta[colnames(nmf_flare),],  method = "lm"), 
nmf_flare_lmer = getSignificantFeaturesCytoNMF(nmf_flare, meta[colnames(nmf_flare),], method = "lmer"), 
nmf_treat_lm = getSignificantFeaturesCytoNMF(nmf_treat, meta[colnames(nmf_treat),],  method = "lm"), 
nmf_treat_lmer = getSignificantFeaturesCytoNMF(nmf_treat, meta[colnames(nmf_treat),], method = "lmer")
) 


cytoNMF_diff_res_summary <- summarizeDiffExp(cytoNMF_diff, type = "nmf/cyto")

#-------------------------------------------------------------------------------
# Combine P-values 
#-------------------------------------------------------------------------------

combine_FlareTreat_pvals <- function(de_flare, de_treat, type){
  if(type=="deseq"){
    names <- c("feature", "pvalue") 
  } else if(type == "lmer"){
    names <- c("name", "p.value")
  } else if(type=="limma"){
    names <- c("feature", "P.Value")
  }
  
  combined_pvals <- lapply(list("flare" = de_flare, 
                                "treat" = de_treat), 
                           function(x){
                             df <- x[c(names)]
                           }) %>% 
    bind_rows(, .id = "study_period") %>% 
    rename("feature" = names[1]) %>%
    pivot_wider(values_from = names[2],
                names_from = study_period,
                names_prefix = "p_",
                id_cols = feature) %>% 
    drop_na() %>%
    rowwise() %>%
    mutate(combined_pval = poolr::fisher(c_across(c(p_flare, p_treat)))$p)
  
  combined_pvals$combined_padj <- p.adjust(combined_pvals$combined_pval)
  
  return(combined_pvals)
  
}


pvals_combined <- list(
  cyto = combine_FlareTreat_pvals(cytoNMF_diff[["cyto_flare_lmer"]], 
                                   cytoNMF_diff[["cyto_treat_lmer"]], type="lmer"),
  nmf = combine_FlareTreat_pvals(cytoNMF_diff[["nmf_flare_lmer"]], 
                                  cytoNMF_diff[["nmf_treat_lmer"]], type="lmer"),
  rna = combine_FlareTreat_pvals(diff_features_res[["rna_flare_deseq"]], 
                                  diff_features_res[["rna_treat_deseq"]], type="deseq"),
  micro = combine_FlareTreat_pvals(diff_features_res[["micro_flare_limmaBlock"]], 
                                   diff_features_res[["micro_treat_limmaBlock"]], type="limma"),
  lipid = combine_FlareTreat_pvals(diff_features_res[["lipid_flare_limmaBlock"]], 
                                   diff_features_res[["lipid_treat_limmaBlock"]], type="limma")
) %>% bind_rows(.id = "type")

write_csv(pvals_combined, paste0(tab_dir, "00_df_pvals.csv"))

#-------------------------------------------------------------------------------
# Write out significant features 
#-------------------------------------------------------------------------------

sig_features_summary <-
  bind_rows(cytoNMF_diff_res_summary, diff_features_res_summary) %>%
  separate_wider_delim(data_set, names = c("type", "period", "model"), delim = "_")

sig_features <- list(
   "rna_flare" = diff_features_res[["rna_flare_deseq"]] %>% filter(de == T) %>% pull(feature),
   "micro_flare" = diff_features_res[["micro_flare_limmaBlock"]] %>% filter(de == T) %>% pull(feature),
   "lipid_flare" = diff_features_res[["lipid_flare_limmaBlock"]] %>% filter(de == T) %>% pull(feature),
   "nmf_flare" = cytoNMF_diff[["nmf_flare_lmer"]] %>% filter(de == T) %>% pull(name),
   "cyto_flare" = cytoNMF_diff[["cyto_flare_lmer"]] %>% filter(de == T) %>% pull(name),
   "rna_treat" = diff_features_res[["rna_treat_limmaBlock"]] %>% filter(de == T) %>% pull(feature),
   "micro_treat" = diff_features_res[["micro_treat_limmaBlock"]] %>% filter(de == T) %>% pull(feature),
   "lipid_treat" = diff_features_res[["lipid_treat_limmaBlock"]] %>% filter(de == T) %>% pull(feature),
   "nmf_treat" = cytoNMF_diff[["nmf_treat_lmer"]] %>% filter(de == T) %>% pull(name),
   "cyto_treat" =cytoNMF_diff[["cyto_flare_lmer"]] %>% filter(de == T) %>% pull(name),
   "bracken_flare" = diff_features_res[["bracken_flare_deseq"]] %>% filter(de == T) %>% pull(feature),
   "bracken_treat" = diff_features_res[["bracken_treat_deseq"]] %>% filter(de == T) %>% pull(feature)
 ) 

#Convert into a tibble

df_sig_features <- 
  tibble(
    group = rep(names(sig_features), times = lengths(sig_features)),
    feature = unlist(sig_features)
    ) %>% 
  separate_wider_delim(cols = group, delim = "_", names = c("group", "study_period")) 


write_csv(df_sig_features, paste0(tab_dir, "00_significant_features.csv"))
write_csv(sig_features_summary, paste0(tab_dir, "00_significant_features_summary.csv"))
