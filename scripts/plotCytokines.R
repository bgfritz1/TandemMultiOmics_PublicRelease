#====================
# Plot cytokine data 
#====================
library(tidyverse)
library(ggtext)

data <- read.delim("./generated_data/tidy_cytodata.csv")

# Split Tandem ID
data <- 
  data %>% 
    mutate(sample = gsub("_", "-", sample)) %>%
    separate(sample, into = c("Project", "Patient_ID", "Sample", "skin_type", "tape_nr"))

#Remove healthy data for now 

data <- subset(data, !grepl("R", data$Patient_ID))

data$skin_type <- factor(data$skin_type, levels=c("TL","TN"), labels=c("LE", "NL"))

# Plot
plt_cyto<-
ggplot(subset(data), 
       aes(x=Sample, y=Conc_ProteinCorrected_pg.µg, color = skin_type))+
  #geom_line()+
  facet_wrap(~target, scales = "free_y") + 
  stat_summary(fun = mean, geom = 'line', aes(group=skin_type))+
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", aes(group=skin_type))+
  #geom_smooth(method="auto", aes(group=skin_type))+
  theme_classic()+
  labs(y="Protein Concentration (pg/μL)", x="Sample", 
       caption = "Cytokine concentrations determined from tape-strips using electrochemoluminescence for 
       <span style='color:#f8766d;'>Lesional</span> and 
       <span style='color:#00bfc4;'>Non-Lesional</span> skin sampled 10 times over the 12 day sampling period.  \n Local 
       treatment was initiated following sample 05. Error bars represent 95 confidence intervals around the mean."
       )+
  theme(plot.caption = element_markdown(size = 10))

plt_cyto

# Plot median + IQR 

plt_cyto_IQR<-
  ggplot(subset(data), 
         aes(x=Sample, y=log(Conc_ProteinCorrected_pg.µg), color = skin_type))+
  #geom_line()+
  facet_wrap(~target, scales = "free_y", ncol = 3) + 
  stat_summary(fun = median, geom = 'line', aes(group=skin_type))+
  stat_summary(
    mapping = aes(group=skin_type),
    fun.min = function(z) { quantile(z,0.25) },
    fun.max = function(z) { quantile(z,0.75) },
    fun = median)+
  #geom_smooth(method="auto", aes(group=skin_type))+
  scale_color_manual(values=c("#d01816", "#13c0be"))+
  theme_classic()+
  labs(y="log2(Protein Concentration(pg/μL))", x="Visit", 
       caption = "Cytokine concentrations (log2-transformed) from tape-strips using electrochemoluminescence from 
       <span style='color:#d01816;'>Lesional</span> and 
       <span style='color:#13c0be;'>Non-Lesional</span> skin over 10 patient visits.  \n Local 
       treatment was initiated following sample 05. Points represent the median and error bars represent the inter quartile range."
  )+
  theme(plot.caption = element_markdown(size = 13),
        plot.caption.position = "plot",
        text = element_text(size=16))

plt_cyto_IQR


ggsave("./figures/plt_cyto.png", plt_cyto)
ggsave("./figures/plt_cyto_IQR.png", plt_cyto_IQR)

#For poster 

ggsave("./figures/plt_cyto.png", plt_cyto)
ggsave("./figures/plt_cyto_IQR.png", plt_cyto_IQR, width = 31, height = 24, units = "cm")

