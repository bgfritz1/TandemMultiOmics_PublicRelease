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

ps_relabund <- transform_sample_counts(ps_genus, function(x) x / sum(x) )

# Subset only staphylococcus 

ps_relabund_staph <- subset_taxa(ps_relabund, Genus == "Staphylococcus")

# Reformat data for plotting 

ps_relabund_staph_melt <- psmelt(ps_relabund_staph)

plot_data<-
ps_relabund_staph_melt %>%
  select(patient_id, sample_nr, skin_type, Genus, Abundance) %>%
  group_by(skin_type, sample_nr) %>%
  summarize(mean_relabundance = mean(Abundance),, sd = sd(Abundance))

#Mke the plot 

pd <- position_dodge(width=0.8)

plt_staphylococcus<-
ggplot(plot_data, aes(x = sample_nr, y = Abundance, fill = skin_type))+
  geom_violin(position=pd, width = 1)+
  geom_boxplot(alpha = 0.2, width = 0.1, position=pd)+
  theme_classic()
  

#================
# Species level 
#================



