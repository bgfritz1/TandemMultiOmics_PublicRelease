#====================
# Plot cytokine data 
#====================
library(tidyverse)

data <- read.delim("../generated_data/tidy_cytodata.csv")

# Split Tandem ID
data <- 
  data %>% 
    mutate(sample = gsub("_", "-", sample)) %>%
    separate(sample, into = c("Project", "Patient_ID", "Sample", "skin_type", "tape_nr"))

#Remove healthy data for now 

data <- subset(data, !grepl("R", data$Patient_ID))


# Plot 
plt_cyto<-
ggplot(subset(data), 
       aes(x=Sample, y=Conc_ProteinCorrected_pg.µg, group = Patient_ID, color = skin_type))+
  #geom_line()+
  facet_wrap(~target, scales = "free_y") + 
  stat_summary(fun = mean, geom = 'line', aes(group=skin_type))+
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", aes(group=skin_type))+
  #geom_smooth(method="auto", aes(group=skin_type))+
  theme_classic()+
  labs(y="Protein Concentration (pg/μL)", "Sample")



ggsave("../figures/plt_cyto.png", plt_cyto)
