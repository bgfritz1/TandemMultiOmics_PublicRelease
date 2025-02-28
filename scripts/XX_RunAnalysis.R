
# Set up config
cat("############  Now Running config file\n")
source(paste0(here::here(), "/scripts/00_config.R"), local = new.env())
cat("############# Done with config\n")

# Run Preprocessing
cat("##############  Running Preprocessing\n")
source(paste0(here::here(), "/scripts/01_PreprocessData.R"), local = new.env())
cat("############ Done with Preprocessing\n")

# Run DE testing
cat("############ Running DE Testing\n")
source(paste0(here::here(), "/scripts/02_IdentifySignificantFeatures_Stratitified.R"), local = new.env())
cat("############ Done with DE Testing\n")

# Run Enrichment Analysis
cat("############ Running Enrichment Analysis\n")
source(paste0(here::here(), "/scripts/03_LongitudinalEnrichment.R"), local = new.env())
cat("############ Done with Enrichment Analysis\n")

# Run Mixcr Analysis
cat("############ Running Enrichment Analysis\n")
source(paste0(here::here(), "/scripts/XX_MixcrAnalysis.R"), local = new.env())
cat("############ Done with Enrichment Analysis\n")

# Run Misc Analysis
cat("############ Running Enrichment Analysis\n")
source(paste0(here::here(), "/scripts/XX_MiscAnalyses.R"), local = new.env())
cat("############ Done with Enrichment Analysis\n")

# Make Figures
cat("############ Making Figures")
source(paste0(here::here(), "/scripts/04_MakeFigures.R"), local = new.env())
cat("############ Done with Figures")