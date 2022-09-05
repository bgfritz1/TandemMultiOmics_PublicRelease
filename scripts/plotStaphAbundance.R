#======================
# Plot Staph over time 
#======================

##!!!Make sure you source the 16Spreprocess script first!!####

source("./scripts/Preprocess_16S.R")

#===============
# Genus level 
#===============

#Glom the taxa at genus level 

ps_genus <- tax_glom(ps, "Genus")

# Transform ps to relative abundance 

ps_species_relabund <- transform_sample_counts(ps_genus, function(x) x / sum(x) )

# Subset only staphylococcus 

ps_relabund_staph <- subset_taxa(ps_species_relabund, Genus == "Staphylococcus")

# Reformat data for plotting 

ps_relabund_staph_melt <- psmelt(ps_relabund_staph)

plot_data<-
ps_relabund_staph_melt %>%
  select(patient_id, sample_nr, skin_type, Genus, Abundance) %>%
  group_by(skin_type, sample_nr)

plot_data$skin_type<-factor(plot_data$skin_type,levels = c("Le","NL"),
                            labels=c("LE","NL"))

#Make the plot 

pd <- position_dodge(width=1)

plt_staphylococcus<-
ggplot(plot_data, aes(x = sample_nr, y = Abundance, fill = skin_type))+
  geom_boxplot(alpha = 0.8, width = 0.8, position = pd )+
  scale_fill_manual(values=c("#d01816", "#13c0be"))+
  labs(x="Sample Number", y = "Relative Abundance", 
       title = "Relative abundance of Staphylococcus species")+
  theme_classic()+
  theme(text=element_text(size=14))

plt_staphylococcus
  
ggsave("./figures/plt_Abundance_staphylococcus.png",plt_staphylococcus, width = 34.4, height = 17.2, units = "cm")

#================
# Species level 
#================

ps_relabund <- transform_sample_counts(ps, function(x) x / sum(x) )
ps_relabund_species <-  tax_glom(ps_relabund, "Species")

ps_relabund_staphaureus <- subset_taxa(ps_relabund_species,
                                 Genus == "Staphylococcus" & Species == "aureus")
# Reformat data for plotting 

ps_relabund_staphaureus_melt <- psmelt(ps_relabund_staphaureus)

sa_plot_data<-
  ps_relabund_staphaureus_melt %>%
  select(patient_id, sample_nr, skin_type, Genus, Abundance) %>%
  group_by(skin_type, sample_nr) %>%
  summarize(median=median(Abundance), sd = sd(Abundance))

plt_saureus<-
  ggplot(sa_plot_data, aes(x = sample_nr, y = log(Abundance), fill = skin_type))+
  geom_point()+
  theme_classic()

#======================
# Quick Plot alpha diversity 
#======================

#prune species 

ps_prune <- prune_taxa(taxa_sums(ps) > 0, ps)

plt_alphaDiv<-
plot_richness(ps_prune, x="sample_nr", measures=c("Shannon"), color = "skin_type")

plt_alphaDiv$layers <- plt_alphaDiv$layers[-1]

plt_alphaDiv<-
  plt_alphaDiv+
    geom_boxplot(aes(color = skin_type), outlier.shape = NA)+
  theme_classic()

plt_alphaDiv

ggsave("./figures/plt_alphadiversity.png", plt_alphaDiv, width = 27, height = 20, units = "cm")

