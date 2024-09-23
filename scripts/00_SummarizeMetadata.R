## ---------------------------------------
##
## Script name: 00_SummarizeMetadata.R
##
## Purpose of script:
## The purpose of this script is to extract tables of 
## TLSS, EASI, POEM, itch, treatments, etc from the metadata. 
## This data can then be summarized and plotted. 
##
## Author: Blaine Fritz
##
## Date Created: 2024-07-11
##
## Email: bgfritz@sund.ku.dk
##
## ---------------------------------------
##
## Notes:
##   
##
## ----------------------------------------

## Setup -----------------------------------------------------------------------

## Clear workspace 
rm(list = ls())

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

## Check that output directories exist and, if not, create them -

checkOutputDir()

## -----------------------------------------------------------------------------


#-------------------------------------------------------------------------------
# Data Import 
#-------------------------------------------------------------------------------

# Import metadata
meta_sample <- read_delim(paste0(tab_dir, "01_metadata_samples.csv"))
meta_inclusion <- read_delim(paste0(tab_dir, "01_meta_inclusion.csv"))

#-------------------------------------------------------------------------------
# Extract TLSS, EASI, POEM, Itch data
#-------------------------------------------------------------------------------

# Extract TLSS, EASI, Itch, POEM data into a list
severity_data <- list(
  "tlss_region" = get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "tlss"),
  
  "tlss_total" = get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "tlss_total"),
  
  "easi_all" = get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "easi"),
  
  "easi_region" = get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "easi_region"),
  
  "easi_total" = get_EASI_TLSS_data(meta_sample, visits = 1:10, type = "easi_total"),
  
  "itch" = 
    meta_sample %>%
    filter(skin_type == "LE") %>%
    select(study_id, visit, pos_itch) %>%
    distinct() %>%
    pivot_wider(id_cols = study_id, 
                names_from = visit, 
                names_prefix = "itch_",
                values_from = pos_itch) %>% 
    select(study_id, paste0("itch_0", 1:9), "itch_10"),
  
  "poem" = 
    meta_sample %>% 
    filter(visit %in% c("01","10") & skin_type == "LE") %>%
    select(study_id, visit, calc_poem) %>% 
    distinct() %>%
    pivot_wider(id_cols = study_id, 
                names_from = visit,
                values_from = c(calc_poem))
)


# Write out the data - invisible to run silently

invisible(
  lapply(seq_along(severity_data), function(x){
    out_name <- paste0("00_df_", names(severity_data)[x], ".csv")
    write_csv(severity_data[[x]], paste0(tab_dir, out_name))
  })
)
  



##################### BELOW OLD CODE FOR GETTING THE TREATMENTS ################

# Import Meta and get interesting cols

# meta <- read_delim(paste0(tab_dir, "01_meta_inclusion.csv")) 
# 
# meta.treatweek2 <- meta %>%
#   filter(visit %in% c("06","07","08","09","10")) %>%
#   select(study_id, visit,
#     steroid.week2_Group1 = ecz_steroid_week2___1,
#     steroid.week2_Group2 = ecz_steroid_week2___2,
#     steroid.week2_Group3 = ecz_steroid_week2___3,
#     steroid.week2_Group4 = ecz_steroid_week2___4,
#     steroid.week2_Protopic = ecz_steroid_week2___5,
#     steroid.week2_Elidel = ecz_steroid_week2___6,
#     steroid.week2_DontKnow = ecz_steroid_week2___99,
#     steroid.week2_Other = ecz_steroid_week2___100,
#   )
# 
# meta.inclusion <- meta %>% 
#   filter(visit == "01") %>% 
#     #Rename some cols for clarity 
#     select(study_id,
#       treat_topicallasttime,
#       treat_None = ecz_treat_2___0,
#       treat_BinyrebarkSalve = ecz_treat_2___1,
#       treat_ElidelorProtopic = ecz_treat_2___2,
#       treat_BinyrebarkTablet = ecz_treat_2___3,
#       treat_OtherTablet = ecz_treat_2___4,
#       treat_DupixentDupilumab = ecz_treat_2___5,
#       treat_LightTherapy = ecz_treat_2___6,
#       treat_AntibioticTablet = ecz_treat_2___7,
#       treat_AntibioticTopical = ecz_treat_2___8,
#       treat_DontKnow = ecz_treat_2___99,
#       steroid_Group1 = ecz_steroid___1,
#       steroid_Group2 = ecz_steroid___2,
#       steroid_Group3 = ecz_steroid___3,
#       steroid_Group4 = ecz_steroid___4,
#       steroid_Protopic = ecz_steroid___5,
#       steroid_Elidel = ecz_steroid___6,
#       steroid_DontKnow = ecz_steroid___99,
#       systemic_Prednisolon = treat_systype___0,
#       systemic_Methotrexate = treat_systype___1,
#       systemic_Imurel = treat_systype___2,
#       systemic_Cellcept = treat_systype___3,
#       systemic_Sandimmun = treat_systype___4,
#       systemic_Dupilumab = treat_systype___5,
#       systemic_Other = treat_systype___6,
#       how_often_bath = bath,
#       last_bath = bath_last,
#       bath.products_None = bath_prod___0,
#       bath.products_Soap = bath_prod___1,
#       bath.products_Showergel = bath_prod___2,
#       bath.products_Oil = bath_prod___3,
#       bath.products_Other = bath_prod___4,
#       diag.allergy = allergy,
#       diag.astma = astma, 
#       diag.allergiceyeinfect = astma_2,
#       diag.hayfever = rhinit,
#       diag.other = other_diseases,
#       diag.flg = flg 
#     )
# 
# 
# # Make a heatmap of the treatment schedule 
# 
# df <- 
#   meta.inclusion %>% 
#     select(-diag.other, -contains("bath"), -treat_topicallasttime) %>%
#     select(where(~ any(. != 0))) %>%#filter all vars where all values are zero 
#     mutate(across(everything(), as.character)) %>% 
#     column_to_rownames("study_id")
# 
# 
# draw(HeatmapAnnotation(df = t(df[1:5,1:5]), 
#                        width = unit(1, "inches"), 
#                        height = unit(5,"inches")


           
