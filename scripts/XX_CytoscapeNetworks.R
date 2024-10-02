## ---------------------------------------
##
## Script name: XX_CytoscapeNetworks.R
##
## Purpose of script:
## This script will create the cytoscape network 
## plots used in the manuscript
## 
##
## Author: Blaine Fritz
##
## Date Created: 2024-07-24
##
## Email: bgfritz@sund.ku.dk
##
## ---------------------------------------
##
## Notes:
##   
##
## ----------------------------------------

#Setup

rm(list = ls())

# configure directories, load libraries and base functions
source(paste0(here::here(), "/scripts/00_config.R"))

#Cytoscape Network Visualization 
library("RCy3")


#-------------------------------------------------------------------------------
# Functions
#-------------------------------------------------------------------------------

create_gif <- function(image_paths, output_gif, panel_labs, size = 50, delay = 200) {
  # Generate a list of annotated images
  images <- lapply(seq_along(image_paths), function(i) {
    # Read image
    img <- image_read(image_paths[[i]])
    
    # Annotate with a label (e.g., "Visit X") in the top left corner
    img_annotated <- image_annotate(img, panel_labs[i], gravity = "northwest", 
                                    color = "black", size = size, location = "+10+10")
    return(img_annotated)
  })
  
  # Combine images into a single image object
  img_sequence <- image_join(images)
  
  # Create the GIF
  gif_animation <- image_animate(img_sequence, delay = delay)
  
  # Write the GIF to file
  image_write(gif_animation, output_gif)
}

# Example usage:
# create_gif(image_paths = list_of_image_paths, output_gif = "output_animation.gif", label_prefix = "Visit ", delay = 200)



#-------------------------------------------------------------------------------
# Import the data
#-------------------------------------------------------------------------------

# Explore the DE features 

df_deseq <- read_delim(paste0(tab_dir, "02_SigFeatures_rna_all.csv"))
df_featgroups <- read_delim(paste0(tab_dir, "03_LongitudinalFeatureGroups.csv"))
df_geneannot <- read_delim(paste0(here::here(), "/data/20240522_AllGenes.csv"))
df_goenrichment <- read_delim(paste0(tab_dir, " 03_rna_GOenrich_flare.csv"))

# This is the main data set 
df_deseq_annot <- df_deseq %>% 
  left_join(df_geneannot %>% select("ensembl_gene_id", "external_gene_name"),
            by = c("feature" = "ensembl_gene_id")) %>% 
  left_join(df_featgroups, by = c("feature", "dir"), relationship = "many-to-many") %>% #genes can be repeated in flare and treated
  mutate("significant" = ifelse((padj < 0.05) & (abs(log2FoldChange) > 1.5), TRUE, FALSE))


#-------------------------------------------------------------------------------
# STRING - Atopic Dermatitis Network over the Study period
#-------------------------------------------------------------------------------

# REMEMBER: CYTOSCAPE MUST BE OPEN for R to talk to it 

# May need to delete any preexisting networks
#deleteAllNetworks()

# Might need to install the STRING app if not already installed 
#installApp("STRINGapp")

#Get the network from string 
string.cmd = 'string disease query disease="atopic dermatitis"' #query string for AD 
commandsRun(string.cmd)

# Set the visual style - https://bioconductor.github.io/BiocWorkshops/cytoscape-automation-in-r-using-rcy3.html#use-case-3---functional-enrichment-of-omics-set.
style.name = "MesenchymalStyle"
defaults.list <- list(NODE_SHAPE="ellipse",
                      NODE_SIZE=60,
                      NODE_FILL_COLOR="#AAAAAA",
                      EDGE_TRANSPARENCY=120)
node.label.map <- mapVisualProperty('node label','display name','p') # p for passthrough; nothing else needed
createVisualStyle(style.name, defaults.list, list(node.label.map))
setVisualStyle(style.name=style.name)


# If you want, cluster with MCL
commandsRun('cluster mcl network="STRING network - atopic dermatitis" inflation_parameter=6"')

# Make a new network based on the clusters 
commandsRun('clusterviz clusterview network="STRING network - atopic dermatitis"') #new name = "STRING network - atopic dermatitis--clustered"

# For each cluster, 

# NOTE! You might want to stop here and apply the y_files layout "Remove Overlaps" to 
# make the plot look a bit nicer. It's not available through the API. 

#Plot the l2FC for each day
lapply(rna_visits, function(x){
  
  df <- df_deseq_annot %>% filter(visit == x)

  loadTableData(df, table.key.column = "display name", data.key.column = "external_gene_name")
  
  # Plot the log2fold changes
  
  minlog2fc <- min(df$log2FoldChange)
  maxlog2fc <- max(df$log2FoldChange)
  data.values <- c(-2,0,2)
  
  #Highlight significant Nodes
  setNodeBorderWidthMapping("significant", c(FALSE, TRUE), widths = c(1,10), 
                            style = style.name, mapping.type="d")
  

  #Set the color scheme
  
  node.colors <- c(rev(RColorBrewer::brewer.pal(length(data.values), "RdBu")))
  
  setNodeColorMapping("log2FoldChange", data.values, node.colors, style = style.name)
  
  setNodeBorderWidthMapping("significant", c(FALSE, TRUE), widths = c(1,10), 
                            style = style.name, mapping.type="d")

  full.path=paste0(here::here(),"/scratch/StringAD_visit_", x)
  exportImage(full.path, 'PNG')
  
  #exportImage(full.path, 'PNG', zoom=200) #.png scaled by 200%
  #exportImage(full.path, 'PDF') #.pdf
})



#Create a gif
panel_labs <- paste0("Visit ", rna_visits)
img_paths1 <- paste0(here::here(),"/scratch/StringAD_visit_", rna_visits, ".png")

create_gif(img_paths1 , 
           paste0(fig_dir, "plt_StringAD_Animated_MCL.gif"), 
           panel_labs = panel_labs)



#-------------------------------------------------------------------------------
# STRING - All DE Genes 
#-------------------------------------------------------------------------------

#Delete any preexisting networks
deleteAllNetworks()

#Get all DE genes
genes <- df_deseq_annot %>% 
  filter(padj < 0.05 & abs(log2FoldChange) > 1.5) %>% 
  select(feature, external_gene_name) %>% distinct() %>% pull(feature)

# Import genes as STRING network 

commandsPOST(paste('string protein query taxonID=9606 cutoff=0.9 newNetName="DEnetwork" query="',
                   paste(genes, collapse=","),'"',sep=""))

#Set some default styles
style.name = "MesenchymalStyle"
defaults.list <- list(NODE_SHAPE="ellipse",
                      NODE_SIZE=60,
                      NODE_FILL_COLOR="#AAAAAA",
                      EDGE_TRANSPARENCY=120)
node.label.map <- mapVisualProperty('node label','display name','p') # p for passthrough; nothing else needed
createVisualStyle(style.name, defaults.list, list(node.label.map))
setVisualStyle(style.name=style.name)

# Cluster string network 

#clustermaker_url <- paste("cluster mcl network=SUID:",current_network_id, sep="")
commandsPOST('cluster mcl network="STRING network - DEnetwork"')

commandsRun('clusterviz clusterview network="STRING network - DEnetwork"') 

# Color with log2FoldChange
lapply(rna_visits, function(x){
  
  df <- df_deseq_annot %>% filter(visit == x)
  
  loadTableData(df, table.key.column = "display name", data.key.column = "external_gene_name", network = "STRING network - DEnetwork--clustered")
  
  # Plot the log2fold changes
  
  minlog2fc <- min(df$log2FoldChange)
  maxlog2fc <- max(df$log2FoldChange)
  data.values = c(-2, 0, 2)
  
  #Set the color scheme
  
  node.colors <- c(rev(RColorBrewer::brewer.pal(length(data.values), "RdBu")))
  
  #Color By longitudinal Group
  group.vals <- unique(df$group)
  node.border.colors <- RColorBrewer::brewer.pal(length(unique(df$group)), "Set3")
  
  setNodeBorderColorMapping("group", group.vals, node.border.colors,style = style.name, mapping.type="d")

  
  setNodeColorMapping("log2FoldChange", data.values, node.colors, style = style.name)
  
  full.path=paste0(here::here(),"/scratch/StringDE_Clustered_visit_", x)
  exportImage(full.path, 'PNG')
  #exportImage(full.path, 'PNG', zoom=200) #.png scaled by 200%
  #exportImage(full.path, 'PDF') #.pdf

})

img_clust_paths <- paste0(here::here(), "/scratch/StringDE_Clustered_visit_", rna_visits, ".png")

create_gif(img_clust_paths, paste0(fig_dir, "plt_StringDE_MCL_animated.gif"),
           panel_labs = panel_labs)

