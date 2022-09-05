#================================
# Preprocess Severity Score Data 
#================================

#==================
# Define Functions
#==================

FormatSeverityData <- function(path){
  require("readxl")
  require("tidyr")
  data <- readxl::read_xlsx("./data/severity_score/TANDEMMikrobiom_Severity_TilBlaine.xlsx")
  
  data %>%
    separate(redcap_event_name, into = c(NA,"Visit", NA, "Arm")) %>%
    filter(Visit != "completion") %>% #No severity data is collected at completion
    mutate(Visit = factor(Visit, 
                             levels = c("1","2","3","4","5","6","7","8","9","10")))
    
}


#=================
# Main
#=================

data <- FormatSeverityData("./data/severity_score/TANDEMMikrobiom_Severity_TilBlaine.xlsx")



#======
# Plot 
#======

#TLSS - Boxplot 
plt_boxplot_tlss<-
ggplot(data, aes(x=Visit, y = total_tlss))+
  geom_jitter(position = position_jitter(width = 0.12, height = 0.08))+
  geom_violin(alpha = 0, adjust = 2)+
  theme_classic()+
  scale_y_continuous(breaks = seq(0,14, by = 1))+
  labs(x="Visit", y = "TLSS Score", 
       title = "Total Lesion Severity Score (TLSS)")+
  theme(text = element_text(size=14))


#TLSS - All patients 
plt_tlss_patient<-
ggplot(data, aes(x=Visit, y = total_tlss, group = study_id))+
  geom_point()+
  geom_line()+
  facet_wrap(~study_id)+
  theme_classic()



#=====NOTE! When interpreting EASI score, see README in data/severity_score/ folder!!!!


#==============
# Export Plots 
#==============

ggsave("./figures/tlss_boxplot.png", plt_boxplot_tlss, width = 20, height = 15, units = "cm")
ggsave("./figures/tlss_patient.png", plt_tlss_patient, width = 20, height = 15, units = "cm")
