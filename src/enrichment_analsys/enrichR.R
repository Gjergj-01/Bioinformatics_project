library(enrichR)
library(ggplot2)
library(forcats)
library(stringr)

setwd("~/Desktop/current_semester/Bioinformatics/project")
source("src/enrichment_analsys/getEnrichment.R")
source("src/enrichment_analsys/getEnrichmentPlot.R")

dataset <- "LUAD"

dirRes <- "results/"

if (!dir.exists(dirRes)) {
  dir.create(dirRes)
} else {
  print(paste("The directory", dirRes, "already exists"))
}

dirDataset <- paste0(dirRes, dataset, "/")

if (!dir.exists(dirDataset)) {
  dir.create(dirDataset)
} else {
  print(paste("The directory", dirDataset, "already exists"))
}

dirEnrich <- paste0(dirDataset, "Functional_Enrichment/")

if (!dir.exists(dirEnrich)) {
  dir.create(dirEnrich)
} else {
  print(paste("The directory", dirEnrich, "already exists"))
}

############################################################
top_term <- 10
thr_pval <- 0.05
############################################################

# file_input_list <- paste0(dirDataset, "DEG.txt")
file_input_list <- "results/DEG_results.txt"

# DisGeNET → in Diseases/Drugs
# Perform enrichment analysis on your gene or variant lists to 
# identify significant associations with diseases and phenotypes 


dbs <- listEnrichrDbs()
dbs <- c("DisGeNET", 
         "GO_Molecular_Function_2025", 
         "GO_Biological_Process_2025", 
         "KEGG_2026", 
         "TRANSFAC_and_JASPAR_PWMs")

input_list <- read.table(file_input_list, sep = "\t", header = T, 
                         check.names = F, quote = "")

list <- split(input_list$genes, input_list$direction)

df <- lapply(list, function(x) {
  enrichr(x, dbs)
})

getEnrichment(df$UP, "UP")
getEnrichment(df$DOWN, "DOWN")







