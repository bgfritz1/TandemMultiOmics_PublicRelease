#==========================
# Make plot of NMF data 
#==========================

library(tidyverse)
library(dplyr)
library(ggtext)

data_nmf <- 
  read_delim("./data/NMF/NMF_Rformatted.tsv", col_types = "c") %>%
    dplyr::select(ID, Visit, Skin_type, totalNMF_corrected) %>%
    filter(!is.na(as.numeric(totalNMF_corrected))) %>%
    mutate("totalNMF_corrected" = as.numeric(totalNMF_corrected),
           "ID" = factor(ID, levels = c(seq(1,41), NA)))
    
    


# Make the plot 

#All Data 

plt_NMF_IQR<-
  ggplot(subset(data_nmf, Skin_type!="Ctrl"), 
         aes(x=factor(Visit), y=log2(totalNMF_corrected), color = Skin_type))+
  #geom_line()+
  stat_summary(fun = median, geom = 'line', aes(group=Skin_type))+
  stat_summary(
    mapping = aes(group=Skin_type),
    fun.min = function(z) { quantile(z,0.25) },
    fun.max = function(z) { quantile(z,0.75) },
    fun = median)+
  #geom_smooth(method="auto", aes(group=skin_type))+
  scale_color_manual(values=c("#d01816", "#13c0be"))+
  theme_classic()+
  labs(y="log2(total_NMF_concentration(nmol/ug Protein))", x="Visit", 
       caption = "Total NMF (log2-transformed) from 
       <span style='color:#d01816;'>Lesional</span> and 
       <span style='color:#13c0be;'>Non-Lesional</span> skin over 10 patient visits.  \n Local 
       treatment was initiated after day 05. Points represent the median and error bars represent the inter quartile range."
  )+
  theme(plot.caption = element_markdown(size = 13),
        plot.caption.position = "plot",
        text = element_text(size=16))

plt_NMF_IQR


# By Patient 

plt_NMF_IQR_patient<-
  ggplot(subset(data_nmf, Skin_type!="Ctrl"), 
         aes(x=factor(Visit), y=log2(totalNMF_corrected), color = Skin_type))+
  #geom_line()+
  stat_summary(fun = median, geom = 'line', aes(group=Skin_type))+
  stat_summary(
    mapping = aes(group=Skin_type),
    fun.min = function(z) { quantile(z,0.25) },
    fun.max = function(z) { quantile(z,0.75) },
    fun = median)+
  #geom_smooth(method="auto", aes(group=skin_type))+
  facet_wrap(~ID, ncol = 8, scales = "free_y")+
  scale_color_manual(values=c("#d01816", "#13c0be"))+
  theme_classic()+
  labs(y="log2(total_NMF_concentration(nmol/ug Protein))", x="Visit", 
       caption = "Total NMF (log2-transformed) from 
       <span style='color:#d01816;'>Lesional</span> and 
       <span style='color:#13c0be;'>Non-Lesional</span> skin over 10 patient visits.  \n Local 
       treatment was initiated after day 05. Points represent the median and error bars represent the inter quartile range."
  )+
  theme(plot.caption = element_markdown(size = 13),
        plot.caption.position = "plot",
        text = element_text(size=16))

plt_NMF_IQR_patient


ggsave("./figures/plt_NMF_IQR_all.png",plt_NMF_IQR, width = 31.5, height = 24, units = "cm")
ggsave("./figures/plt_NMF_IQR_patient.png",plt_NMF_IQR_patient, width = 40, height = 24, units = "cm")
