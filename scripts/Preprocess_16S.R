#======================
# Preprocess 16S Data
#======================
library(tidyverse)
library(phyloseq)

#===========
# Functions
#===========

import16Smetadata <- function(filepath){
  require(readr, quietly = T)
  require(dplyr, quietly = T)
  
  data <- 
    read_delim(filepath, col_types = "c") %>% 
      separate(sample_id, 
          into = c("project", "patient_id", "sample_nr", "type", "skin_type"), 
          sep = "-") %>%
      mutate("patient_type" = if_else(grepl("R", patient_id), "Healthy", "AD")) %>%
      unite("sample_xref", c(project, patient_id, sample_nr, skin_type), 
            sep = "", remove = F) %>%
      mutate("sample_xref" = toupper(sample_xref))
  df <- as.data.frame(data)
  row.names(df) <- df$library
  return(df)
}

import16Sdata <- function(filepath){
  data <- readRDS(filepath)
}

importTaxa <- function(filepath){
  data <- readRDS(filepath)
}


processPhyloseq <- function(ps_oject){
  #Rename ASVs and store in refseq object
  
  dna <- Biostrings::DNAStringSet(taxa_names(ps_oject))
  names(dna) <- taxa_names(ps_oject)
  ps_oject <- merge_phyloseq(ps_oject, dna)
  taxa_names(ps_oject) <- paste0("ASV", seq(ntaxa(ps_oject)))
  
  #Filter to get only Le and Sk samples
  ps_filtered <- subset_samples(ps_oject, skin_type %in% c("Le", "NL"))
  
}


PrevAbundFilter <- function(ps){
  #Transform to relative abundance 
  ps_relabund <- transform_sample_counts(ps, function(x) x / sum(x))
  
  #Remove taxa not seen with relative abundance >0.001 in less than 10% of samples
  ps_Filt <- filter_taxa(ps_relabund, function(x) sum(x > 0.001) > (0.1*length(x)), FALSE)

}


clr_transform <- function(x, constant=0.5, log=2) {
  # CLR-transform function. Sample must be rows and OTUs columns.
  #
  # Function taken from: 
  # https://rdrr.io/github/cjschulz/micromixR/src/R/normalize.R
  #
  if (log == 2) {
    print("clr transorm log base 2")
    log.t <- (log2(x + constant))
  } else if (log == 10) {
    print("clr transorm log base 20")
    log.t <- (log10(x + constant))
  } else if (log == "e") {
    print("clr transorm natural log base")
    log.t <- (log(x + constant))
  }  else 
    print("clr transorm log base 2")
  log.t <- (log2(x + constant))
  
  log.t <- apply(log.t, 2, as.numeric)
  clr.t <- (log.t)-rowMeans(log.t)
  row.names(clr.t) <- row.names(x)
  return(clr.t)
}


#=====
#Main
#=====

#Import the data and metadata 
data_16S <- import16Sdata("./generated_data/dada2/seqTab.nochimeras.RDS")
metadata_16S <- import16Smetadata("./metadata/16S_sample_data.tsv")
taxa_16S <- importTaxa("./generated_data/dada2/taxa-sp.RDS")

# Metadata rownames must match sample names in data 

metadata_16S <- metadata_16S[row.names(data_16S),]
stopifnot(all(rownames(metadata_16S) == rownames(data_16S)))

#Convert data rownames to match metadata/rna_seq samples
row.names(metadata_16S) <- metadata_16S$sample_xref
rownames(data_16S) <- metadata_16S$sample_xref

# Make the as a phyloseq_object

ps <- phyloseq(otu_table(data_16S, taxa_are_rows = F),
               sample_data(metadata_16S),
               tax_table(taxa_16S))

ps <- processPhyloseq(ps)


#Filter out archea, chlorophyll

ps <- subset_taxa(ps, Kingdom=="Bacteria")


#Summarize and Abund/Prevalence filter each level of taxonomy

levels <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")

ps_summarize <- lapply(levels, function(x){
  print(x)
  print(rank_names(ps))
  
  #summarized at a certain level
  ps_summarized <- tax_glom(ps, x)
  
  #Rename the ASVs to include the taxa info
  new_ASVnames <- data.frame(tax_table(ps_summarized)) %>%
                      unite("new_ASV_names", everything(), sep = ";", na.rm=T) %>%
                      pull("new_ASV_names") 
  
  new_ASVnames <- paste0(new_ASVnames, "_", row.names(tax_table(ps_summarized)))
  
  taxa_names(ps_summarized) <- new_ASVnames
  
  #Get taxa to keep 
  keep_taxa <- PrevAbundFilter(ps_summarized)
  
  #Filter 
  out <- prune_taxa(keep_taxa, ps_summarized)
})


#Extract the OTU tables and concatenate

concat_otus<-
lapply(ps_summarize, function(x){
  otus <- data.frame(otu_table(x))
})

concat_otus<-bind_cols(concat_otus)


#Perform CLR transform

OTU_table_out <- clr_transform(concat_otus)

#Order sample names and make capitalized for easier comparisons 

OTU_table_out <- OTU_table_out[order(row.names(OTU_table_out)),]
row.names(OTU_table_out) <- toupper(row.names(OTU_table_out))

#Also, remove "s" from Sample names for consistency with RNA data



write.table(OTU_table_out, 
            "./generated_data/OTUtable_summarized_CLR.tsv", 
            sep = "\t", quote = F)


write_rds(ps, "./generated_data/16Sphyloseq_obect.RDS")


















