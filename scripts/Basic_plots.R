#============================================
#Basic Visualizations/Analysis of Initial Tandem Data 
#============================================
library(tidyverse)
library(ggtext)
library(phyloseq)

#===
# Import Data 
#===

#RNA-seq data 

genes <- read.table("./generated_data/rna_counts_Proteincoding_vst_25prcntile.tsv")

#16S data 

ps <- readRDS("./generated_data/16Sphyloseq_obect.RDS")

#Kraken data 

kraken_data <- read.delim("./generated_data/kraken_data.tsv")

#Metadata
metadata_rna <- read.delim("./metadata/RNA_seq_metadata.tsv", colClasses = "character")
metadata_16S <- read.delim("./metadata/16S_sample_data.tsv")


# fix up metadata_rna
metadata_rna <- metadata_rna %>% 
                  unite("xref", c(project, patient, day, skin_type), remove = F, sep ="")

row.names(metadata_rna) <- metadata_rna$xref

#==========================================
# Plot Bacterial counts LV vs NL over time 
#==========================================

kraken_data <- 
  kraken_data %>%
    left_join(metadata_rna, by = c("Sample_ID" = "sample"))                   




#For each patient, check difference between bac prcnt between LE and NL
kraken_diff <- 
  kraken_data %>%
    select(patient, day, skin_type, Bac_prcnt) %>%
    group_by(patient, day) %>%
    summarize(diff = diff(Bac_prcnt))

diff_kraken_plot<-
ggplot(kraken_diff, aes(x=as.numeric(day), y = diff, group = patient))+
  geom_rect(aes(xmin = 1 , xmax = 5.5, ymin= -Inf, ymax = Inf, fill = "#a5c9e6"), color = NA, alpha = 0.01, show.legend = F)+
  geom_rect(aes(xmin = 5.5 , xmax = 10, ymin= -Inf, ymax = Inf, fill ="#e5f0ff"), color = NA, alpha = 0.005, show.legend = F)+
  geom_line(aes(x=as.numeric(day), y = diff, group = patient))+
  scale_x_continuous(breaks = seq(1,10), limits = c(1,10))+
  labs(x = "Sample Day", y = "Difference (LE-NL)", 
      caption= "Difference between the % of bacterial reads in Lesional and Non-lesional skin for each patient 
      during 
      <span style='color:#f20000;'>flare development</span> and 
      <span style='color:#003091;'>flare-reduction (using treatment)</span> ")+
  theme(plot.caption = element_markdown(size = 12))
  

ggsave("./figures/kraken_diff.png", diff_kraken_plot, width = 30, height = 20, units = "cm")


#=========================================
# Plot RNA-seq data 
#=========================================

#PCA-plot
library(PCAtools)

pca_obj <- pca(genes, metadata = metadata_rna)

plt_pca <- 
biplot(pca_obj,
       colby = 'skin_type',
       hline = 0, vline = 0,
       legendPosition = 'right', lab= NULL)

ggsave("./figures/kraken_diff.png", plt_pca)


plt_pca_ellipse <- 
  biplot(pca_obj,
         colby = 'skin_type',
         hline = 0, vline = 0,
         legendPosition = 'right', lab= NULL,
         # encircle config
         ellipse = T,
         ellipseLevel = 0.9)


plt_pca_ellipse_expanded <- 
  biplot(pca_obj,
         colby = 'skin_type',
         shape = 'day',
         hline = 0, vline = 0,
         legendPosition = 'right', lab= NULL,
         # encircle config
         ellipse = T,
         ellipseLevel = 0.9,
         encircleAlpha = 0.2,
         pointSize = 5)+
  scale_color_manual(values=c("#d01816", "#13c0be"))+
  guides(shape=guide_legend("Visit"))+
  labs(caption="PCA plot showing overall gene expression profiles between 
  <span style='color:#d01816;'>Lesional</span> and 
  <span style='color:#13c0be;'>Non-Lesional</span> skin over 10 patient visits.")+
  theme(plot.caption = element_markdown(size = 14))

plt_pca_ellipse_expanded 

ggsave("./figures/plt_pca.png", plt_pca)
ggsave("./figures/plt_pca_ellipse.png", plt_pca_ellipse)
ggsave("./figures/plt_pca_ellipse_expanded.png", plt_pca_ellipse_expanded,
       height = 23.6, width = 31.5, units = "cm")



#=======================================================
# Plot alpha and beta diversity over time for NL and LE
#=======================================================

# Define functions 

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
  ps_Filt <- filter_taxa(ps_relabund, function(x) sum(x > 0.001) > (0.1*length(x)), TRUE)
  
}


# Process the PS file 

ps_LEorNL<- subset_samples(ps, skin_type %in% c("Le", "NL"))

plt_richness<-
plot_richness(ps, x = "sample_nr", color  = "skin_type", measures = "Shannon")+
  stat_summary(aes(x=sample_nr, y = value, group = skin_type), fun=median, geom="line", size = 3)

ggsave("./figures/plt_richness.png", plt_richness)


# Focus on the more abundant species ( >0.001% rel abund in at least 10% of samples)

ps_LEorNL_filtered <- PrevAbundFilter(ps_LEorNL)

ps_LEorNL_filtered_nmds  <- ordinate(ps_LEorNL_filtered,"NMDS", "bray", trymax = 1000)




plot_ordination(ps_LEorNL_filtered, ps_LEorNL_filtered_CA, "samples", color = "patient_id") + 
    geom_line() + geom_point(size=5) 
