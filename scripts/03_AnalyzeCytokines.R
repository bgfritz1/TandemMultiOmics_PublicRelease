## ---------------------------------------
##
## Script name: 03_Cytokine_Analysis
##
## Purpose of script: 
## Individual Analysis of the Cytokine data 
##
## Author: Blaine Fritz
##
## Date Created: 2024-04-26
##
## Email: bgfritz@sund.ku.dk
##
## ---------------------------------------
##
## Notes:
## - All cytokine levels are in 
##   
##
## ----------------------------------------

#Setup# ------------------------------------------------------------------------


## Clear workspace 
rm(list = ls())

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

## Check that output directories exist and, if not, create them ----------------

checkOutputDir()

#### Analysis ------------------------------------------------------------------


## Read in the Data 

cyto_raw <- read_delim(paste0(tab_dir, "01_cyto_preproc.csv"))

meta <-read_delim(paste0(tab_dir, "01_metadata_samples.csv")) %>%
        filter(sample %in% cyto_raw$sample) %>%
        mutate(study_period = case_when(
          (skin_type %in% c("LE", "NL") & 
             (visit %in% c("01", "02", "03", "04", "05"))) ~ "flare",
           (skin_type %in% c("LE", "NL")) & 
              (visit %in% c("06", "07", "08", "09", ("10"))) ~ "treatment",
            skin_type %in% c("NS", "SK") ~ "control"
        )) %>% relocate(study_period, .before = type)


cyto_long <- cyto_raw %>% 
  pivot_longer(cols = -sample, names_to = "cytokine", 
               values_to = "pg_ug") %>%
  left_join(meta, by = c("sample")) 


#-------------------------------------------------------------------------------
# Overall Cytokine Concentration -----------------------------------------------
#-------------------------------------------------------------------------------

# Compare Mean Overall Between Groups 

lm1 <- lm(log2(pg_ug) ~ 0 + cytokine, data = cyto_long) #reference level?

plt_cyto_boxplot_All <- 
  ggplot(cyto_long, aes(x=fct_reorder(cytokine, Mean, .desc = T), y = log2(pg_ug), color = study_period))+
  geom_boxplot(position = "dodge")+
  geom_point(alpha=0.1, position = position_jitterdodge(jitter.width = 0.03))+
  scale_color_manual(values = StudyPeriodCols)+
  labs(y = "Log2(Protein<sub>pg/μg</sub>)",
       x = "Cytokine")



#-------------------------------------------------------------------------------
# How do cytokines change over a flare? ----------------------------------------
#-------------------------------------------------------------------------------

# Lets first try to model log2(concentration) vs day(1-5) for LE skin 

cyto_long_mixedmod <- 
  cyto_long %>% 
  filter(skin_type == "LE" & study_period == "flare") %>%
  nest_by(cytokine) %>%
  mutate(mod = list(lme4::lmer(log2(pg_ug) ~ as.numeric(visit) + (1|study_id), data = data))) %>% 
  reframe(broom.mixed::tidy(mod, conf.int=TRUE))

plt_LE_cyto_effects<-
cyto_long_mixedmod %>%
  filter(grepl("visit", term)) %>%
  ggplot(aes(y=cytokine, x = estimate))+
  geom_point()+
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0)+
  geom_vline(xintercept=0, lty=2)

plt_LE_cyto_effects

# Looks like we find the largest effects for Il-18, IL-31 (up) and MDC, IL-1A (down) over
# over time, but they're not that big 

#-------------------------------------------------------------------------------
# Lets look closer at IL-18, the "largest" effect 
#-------------------------------------------------------------------------------¨

# Calculate the difference in Day5 and Day1

cyto_long_cumulative <- 
  cyto_long %>% 
  filter(skin_type == "LE" & study_period == "flare") %>%
  arrange(study_id, visit) %>%
  filter(visit %in% c("01","05"))%>%
  group_by(cytokine, study_id) %>%
  mutate(diff_D5toD1=diff(pg_ug))%>%
  ungroup()

cyto_long_cumulative %>% 
  filter(visit == "05") %>%
  ggplot(aes(x=cytokine, y=diff_D5toD1))+
  geom_jitter(width = 0.1, size = 3, aes(color = factor(total_tlss)))+
  facet_wrap(~cytokine, scales = "free", ncol = 6)+
  geom_hline(yintercept=0,linetype=2)+
  scale_color_manual(values = TLSS_cols)+
  theme(axis.text.x = element_blank(),
        panel.background = element_rect(colour = "black", fill=NA))


