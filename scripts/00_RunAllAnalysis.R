#!/usr/bin/env Rscript


##########################################################################################
# This is the main script for reproducing the analysis, figures, and manuscript
# associated with the article. 
#
# To run only the non-GDPR sensitive analysis - uncomment the code in section A, below
#########################################################################################

# Initialize the config directory - this should always be run 

cat('---\nStarting full analysis pipeline for Tandem_Article\n---\n')

# 1. Load configuration

cat(sprintf('[%s] Sourcing 00_config.R...\n', Sys.time()))
source('scripts/00_config.R')


# ###############################################################################################
# # A. GDPR Sensitive Data - Uncomment the below code if running using the full, gdpr-sensitive
# #    dataset
# ###############################################################################################

# cat('---\nStarting full analysis pipeline for Tandem_Article\n---\n')

# # 1. Load configuration

# cat(sprintf('[%s] Sourcing 00_config.R...\n', Sys.time()))
# source('scripts/00_config.R')

# # 2. Preprocess data
# cat(sprintf('[%s] Running 01_PreprocessData.R...\n', Sys.time()))
# source('scripts/01_PreprocessData.R')

# # 3. Analyze Severity Metrics
# cat(sprintf('[%s] Running analysis/Severity_Metrics.R...\n', Sys.time()))
# source('scripts/analysis/Severity_Metrics.R')

# # 4. Analyze Microbiome
# cat(sprintf('[%s] Running analysis/Microbiome_Analysis.R...\n', Sys.time()))
# source('scripts/analysis/Microbiome_Analysis.R')

# # 5. Analyze Cytokine
# cat(sprintf('[%s] Running analysis/Cytokine_Analysis.R...\n', Sys.time()))
# source('scripts/analysis/Cytokine_Analysis.R')

# # 6. Analyze NMF
# cat(sprintf('[%s] Running analysis/NMF_Analysis.R...\n', Sys.time()))
# source('scripts/analysis/NMF_Analysis.R')

# # 8. Analyze RNA 
# cat(sprintf('[%s] Running analysis/RNAseq_Analysis.R...\n', Sys.time()))
# source('scripts/analysis/RNAseq_Analysis.R')

# # 9. Analyze TCRs
# cat(sprintf('[%s] Running analysis/MiXCR_Analysis.R...\n', Sys.time()))
# source('scripts/analysis/MiXCR_Analysis.R')

# # 10. Analyze Lipid
# cat(sprintf('[%s] Running analysis/Lipid_Analysis.R...\n', Sys.time()))
# source('scripts/analysis/Lipid_Analysis.R')

# cat(sprintf('[%s] Running analysis/SkinBarrierFocusedv2.R...\n', Sys.time()))
# source("scripts/analysis/SkinBarrierFocusedv2.R")

# cat(sprintf('[%s] Running analysis/InflammationAnalysis.R...\n', Sys.time()))
# source("scripts/analysis/InflammationAnalysis.R")

# # Make Figures 
# for (i in 1:7){
#   cat(sprintf('[%s] Generating Figure %d...\n', Sys.time(), i))
#    source(paste0('scripts/figures/Figure', i, '.R'))
# }

###############################################################################################

# To render figures from non-GDPR sensitiive data,
# Make Figures 

for (i in 1:7){
  cat(sprintf('[%s] Generating Figure %d...\n', Sys.time(), i))
   source(paste0('scripts/figures/Figure', i, '_Manu_NoIDs.R'))
}

source(paste0('scripts/figures/Figure8.R')) #doesn't require gdpr

# Knit the manuscript ----------------------------------------------------------------------------------------------
# Note that the figure section of the .Rmd file needs to be change depending on whether you're using the GDPR or non-gdpr figures

# 6. Render the final R Markdown article
cat(sprintf('[%s] Rendering Tandem_Article.Rmd...\n', Sys.time()))
rmarkdown::render('doc/Tandem_Article/Tandem_Article.Rmd',
                  output_format = 'all',
                  output_dir = 'doc/Tandem_Article/')

cat('---\nAnalysis and manuscript rendering complete!\n---\n')
