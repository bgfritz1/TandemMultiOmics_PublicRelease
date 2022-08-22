#===========================
# Process Kraken count data
#===========================

kraken_dir <- "./data/kraken/"
metadata <- read.delim("./metadata/RNA_seq_metadata.tsv")

#=============
# Functions 
#=============

kraken_data <- 
  list.files(kraken_dir, full.names = T) %>%
  set_names(., nm = map(.x = ., ~gsub(".kraken.report", "", basename(.x)))) %>%
  map(function(x) {
    x <- read.delim(x, header = F)
    x$V6 <- trimws(x$V6, which = "left")
    x <- subset(x, V6 %in% c("root", "Bacteria", "Homo sapiens"))
    return(x)}) %>%
  map_df(~as.data.frame(.x), .id = "Sample_ID") %>%
  select(Sample_ID, "Percent_assigned" = V1, "Total_assigned" = V2, "Organism" = V6) %>%
  group_by(Sample_ID) %>%
  summarise(
    "Total_reads" = Total_assigned[Organism=="root"],
    "Bac_reads" = Total_assigned[Organism=="Bacteria"],
    "Human_reads" = Total_assigned[Organism=="Homo sapiens"],
    "Bac_prcnt" = Percent_assigned[Organism=="Bacteria"],
    "Human_prcnt" = Percent_assigned[Organism=="Homo sapiens"])

#Extract Names - There probably is a better way to do this
kraken_names <- 
  list.files(kraken_dir, full.names = T) %>%
  set_names(., nm = map(.x = ., ~gsub(".kraken.out", "", basename(.x)))) %>%
  map(function(x) {
    x <- read.delim(x, header = F)
    x$V6 <- trimws(x$V6, which = "left")
    x <- subset(x, V6 %in% c("root", "Bacteria", "Homo sapiens"))
    return(x)}) %>%
  map_df(~as.data.frame(.x), .id = "Sample_ID") %>%
  distinct(Sample_ID)

#Add Sample_ID to kraken data
kraken_data$Sample_ID <- kraken_names$Sample_ID


#Add kraken_results to kmeans metadata 
metadata <- dplyr::left_join(metadata, kraken_data, by=c("sample" ="Sample_ID"))

#Add Category for high bacteria to kmeans metadata 

metadata$high_bacteria_1High0Low <- ifelse(metadata$Bac_prcnt>10, "1", "0") #1 = High, 2=low



#Export Kraken summary data 

write.table(kraken_data, "./generated_data/kraken_data.tsv", 
            sep = "\t",
            quote = F, 
            row.names = F)
