library(readxl)
library(tidyverse)

path <- "../data/cytokines/Kopi af Result file MSD_Cytokiner.xlsx"
out_path <- "../generated_data/tidy_cytodata.csv"

targets <- c("IL-18",
             "IL-22" ,
             "IL-31" ,
             "IL-33" ,
             "IL-8"  ,
             "IP-10" ,
             "MDC"   , 
             "MIP-3α",
             "TARC"  ,
             "VEGF-A",
             "IL-1α" ,
             "IL-1RA")

#Define function for cleaning the data 

makeCytodataTidy <- function(path, out_path, targets, excel_sheet_name){
ugly_data <- read_excel(path, sheet = excel_sheet_name)
#Extract protein concentration data 
protein_data <- ugly_data[-1,c(1,2,3,5)]
colnames(protein_data) <- c("sample", "Plates", "Protein_Plate_#", 
                            "Concentration_protein_µg/mL")
# For each target, get that column and the following two
data_split<-
lapply(targets, function(x){
  index <- grep(x, colnames(ugly_data)) 
  data <- ugly_data[, c(index, index+1, index+2)] 
  colnames(data) <- c("Conc_pg/mL", "Range", "Conc_ProteinCorrected_pg/µg")
  data <- data[-1,]
  #join protein data
  data <- bind_cols(protein_data, data)
  return(data)
})
#Set names for the list 
names(data_split) <- targets
#Bind rows into single data frame
data_tidy <- bind_rows(data_split, .id = "target")
#Write out formatted data 
write.table(data_tidy, out_path, row.names = F, quote = F, sep = "\t")
}

#Run the function=======

makeCytodataTidy(path, out_path, targets, "Results")