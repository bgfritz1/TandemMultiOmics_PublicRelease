#=================================
# Normalization of RNA-seq data
# for Tandem Project
#=================================
library(tidyverse)

#=======================
# Define some functions 
#=======================

getCodingGenes <- function() {
  require(biomaRt)
  mart <- useMart(biomart = "ENSEMBL_MART_ENSEMBL", dataset = "hsapiens_gene_ensembl", host = 'https://www.ensembl.org')
  genes <- biomaRt::getBM(attributes = c("ensembl_gene_id", "external_gene_name", "chromosome_name","transcript_biotype"), 
                          filters = c("transcript_biotype","chromosome_name"),
                          values = list("protein_coding",c(1:22)),
                          mart = mart)
  return(genes)
}

filter_genes <- function(genes, qt){
  genes.sd <- transform(as.data.frame(genes), SD=apply(as.data.frame(genes),1, sd, na.rm = TRUE))
  ## select top genes with high SD (~ variability) across samples
  SD_quantile <- quantile(genes.sd$SD) ## identical to summary(genes.sd$SD)
  SD_cutoff <- SD_quantile[qt] ## 2nd quantile -- 25th percentile.
  genes.sd <- genes.sd[order(genes.sd$SD, decreasing = T),]
  top.variable.genes <- rownames(genes.sd[genes.sd$SD > SD_cutoff,])
  ## subset these genes from gene table
  select <- which(row.names(genes) %in% top.variable.genes)
  genes <- genes[select,]
}

#==========================
# Main 
#==========================

# Import Data 

counts_rna <- read.delim("./data/count_matrix.tsv", row.names = 1)
metadata <- read.delim("./metadata/RNA_seq_metadata.tsv", colClasses = "character")

#Match metadata with counts 
counts_rna <- counts_rna[,metadata$sample]


#Convert SampleNames in counts RNA to match bacteria 
colnames(counts_rna) <- metadata$sample_ID

#=====================
# Filter the counts
#=====================

# Only include protein-coding genes in count data  

genes <- getCodingGenes()

counts_coding <- subset(counts_rna, 
                        row.names(counts_rna) %in% genes$ensembl_gene_id)

# Include only genes expressed in 50% of samples 
counts_coding_filt <- counts_coding[rowSums(counts_coding == 0)/ncol(counts_coding)<0.5,]

# Apply the variance stabilizing transformation 
counts_coding_filt_vst <- DESeq2::vst(as.matrix(counts_coding_filt)) 

#Filter genes to only include top 25th percentile of variable genes 

counts_coding_filt_vst_25prcntile<-filter_genes(counts_coding_filt_vst, 2)

#===================
# Export the Data
#===================

# Write out the csv for the vst transformed data

write.table(counts_coding_filt_vst_25prcntile, 
          "./generated_data/rna_counts_Proteincoding_vst_25prcntile.tsv",sep = "\t",
          row.names = T, col.names = NA, quote = F)


#=================================
# Export lists of split up genes for the 
# lasso paralellization
#=================================
n_splits <- 5

gene_idx <- 1:nrow(counts_coding_filt_vst_25prcntile)
gene_idx_split <- split(gene_idx, sort(gene_idx%%n_splits))

if(length(list.files("./generated_data/gene_splits/")>0)){
  warning("WARNING: Gene split files already exits. Probably want to delete the old ones and rerun 
          this script.")
}


out <- lapply(1:length(test), function(x){
  gene_idx <- test[[x]]
  genes <- rownames(counts_coding_filt_vst_25prcntile)[gene_idx]
  
  dir.create(file.path(getwd(), "/generated_data/gene_splits"), showWarnings = FALSE)
  writeLines(genes, paste0("./generated_data/gene_splits/gene_list_", names(test)[x], ".txt"))
  
})



