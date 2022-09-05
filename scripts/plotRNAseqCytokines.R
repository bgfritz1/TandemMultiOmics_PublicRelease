#=================================================
# Reproducing the Cytokine plot from RNA-seq data
#=================================================

library(biomaRt)
library(DESeq2)
library(tidyverse)

#=============
# Input Data
#=============

data_rna <- read.delim("./data/count_matrix.tsv", row.names = 1)
metadata <- read.delim("./metadata/RNA_seq_metadata.tsv")
cyto_data <- read.delim("./generated_data/tidy_cytodata.csv")

targets <- c("IL18", #IL18
             "IL22" , #IL22
             "IL31" , #IL31
             "IL33" ,
             "CXCL8"  , #IL8
             "CXCL10" , #IP10
             "CCL22"   ,  #MDC
             "CCL20", #MIP-3α
             "CCL17"  , #TARC
             "VEGFA", 
             "IL1A" ,
             "IL1RN",
             #Additional targets not in cytokine data
             "IL4", 
             "IL13",
             "IL17A",
             "TSLP",
             "IL37") # Assoc with downregulation of iflammation. Should behave opposite
                     # of f.eks CXCL8


#================
# Functions
#================

getGeneInfo <- function() {
  require(biomaRt)
  mart <- useMart(biomart = "ENSEMBL_MART_ENSEMBL", dataset = "hsapiens_gene_ensembl", host = 'https://www.ensembl.org')
  genes <- biomaRt::getBM(attributes = c("ensembl_gene_id", "external_gene_name", "chromosome_name","transcript_biotype"), 
                          filters = c("transcript_biotype","chromosome_name"),
                          values = list("protein_coding",c(1:22)),
                          mart = mart)

  return(genes)
}



#===============
# Main
#===============

gene_symbols <- getGeneInfo()

gene_symbols <- subset(gene_symbols, external_gene_name %in% targets)


#Normalize RNA data 

data_rna_vst <- vst(as.matrix(data_rna))


#Extract Genes of Interest

data_rna_vst_cyto <- subset(data_rna_vst, row.names(data_rna_vst) %in% gene_symbols$ensembl_gene_id)

# RNA data wide to long 

plot_data <- 
  data.frame(data_rna_vst_cyto) %>%  
    rownames_to_column("gene_id") %>%
    pivot_longer(cols=starts_with("Tandem"), names_to = "Sample", values_to = "Norm_expression") %>%
    left_join(gene_symbols, by = c("gene_id" = "ensembl_gene_id")) %>%
    left_join(metadata, by = c("Sample" = "sample"))


#Plot the data

plt_cyto_RNA<-
  ggplot(plot_data, 
         aes(x=as.factor(day), y=Norm_expression, group = patient, color = skin_type))+
  #geom_line()+
  facet_wrap(~external_gene_name, scales = "free_y") + 
  stat_summary(fun = mean, geom = 'line', aes(group=skin_type))+
  stat_summary(fun.data = mean_se, geom = "errorbar", aes(group=skin_type))+
  scale_color_manual(values=c("#d01816", "#13c0be"))+
  #geom_smooth(method="auto", aes(group=skin_type))+
  theme_classic()+
  labs(y="Normalized Gene Expression", x = "Sample", 
       main = "Gene Expression of Cytokines of Interest")

ggsave("./figures/plt_cyto_RNA.png", plt_cyto_RNA, width = 40, height = 25, units = "cm")


#Plot the Correlation! 
    




