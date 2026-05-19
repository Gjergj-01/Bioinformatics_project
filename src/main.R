rm(list = ls())

options(stringAsFactors = F)
library(stringr)
library(pheatmap)
library(enrichR)
library(ggplot2)
library(forcats)

setwd("~/Desktop/current_semester/Bioinformatics/project")

#########################################################
# THRESHOLDS AND METADATA

prc_IQR <- 0.1
thr_FC <- 2
thr_pval <- 0.05
paired <- TRUE 
top_term <- 10   # For functional enrichment analysis

########################################################
# SOURCE FILES

source("src/Pre-processing/pre-processing.R")
source("src/Filtering/filtering.R")
source("src/plotting/generate_plots.R")
source("src/enrichment_analsys/getEnrichment.R")
source("src/enrichment_analsys/getEnrichmentPlot.R")

########################################################


########################################################
# STEP 1: Pre processing
########################################################

result <- perform_preProcessing(prc_IQR, thr_FC, thr_pval)

# retrieve the results of the preprocessing step
dataC <- result$dataC
dataN <- result$dataN
data <- result$data
genes <- result$genes
pzN_com <- result$pzN_com
pzC_com <- result$pzC_com

rm(result)

########################################################
# STEP 2: Filtering
########################################################

result <- filter_data(dataC, dataN, data, genes, paired, thr_FC, thr_pval)

# retrieve the results after filtering
genes <- result$genes
data <- result$data
logFC <- result$logFC
pval <- result$pval
pval_adj = result$pval_adj

rm(result)


# Create the needed directories to save the results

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

dirDEG <- paste0(dirDataset, "DEG_analysis/")

if (!dir.exists(dirDEG)) {
  dir.create(dirDEG)
} else {
  print(paste("The directory", dirDEG, "already exists"))
}


########################################################
# STEP 3: Save the results
########################################################

filename_DEG <- "results/LUAD/DEG_analysis/DEG_results.txt"
filename_matrix_DEG = "results/LUAD/DEG_analysis/matrix_DEG.txt"
filename_list_normal = "results/normal_patients.txt"
filename_list_tumor = "results/tumor_patients.txt"

direction <- ifelse(logFC > 0, "UP", "DOWN")
DEG <- data.frame(str_split_fixed(genes, "\\|", 2))
colnames(DEG) <- c("geneSymbol", "ensemble_id")

results <- data.frame(genes = DEG$geneSymbol, ensemble_id = DEG$ensemble_id, 
                      pval = pval, pval_adj = pval_adj, 
                      logFC = logFC, direction = direction)

results <- results[order(results$logFC, decreasing = T), ]

write.table(results, file = filename_DEG, row.names = F, 
            sep = "\t", quote = F)

write.table(data, file = filename_matrix_DEG, row.names = T, col.names = NA, 
            sep = "\t", quote = F)

write.table(pzN_com, file = filename_list_normal, row.names = T, col.names = F, 
            sep = "\t", quote = F)

write.table(pzC_com, file = filename_list_tumor, sep = "\t", 
            col.names = F, row.names = F, quote = F)


########################################################
# STEP 4: Plots
########################################################
get_plots(data, results, direction)


########################################################
# STEP 5: Functional Enrichment Analysis
########################################################

dirEnrich <- paste0(dirDataset, "Functional_Enrichment/")

if (!dir.exists(dirEnrich)) {
  dir.create(dirEnrich)
} else {
  print(paste("The directory", dirEnrich, "already exists"))
}

file_input_list <- "results/LUAD/DEG_analysis/DEG_results.txt"

# Load the dataset
dbs <- listEnrichrDbs()
dbs <- c("DisGeNET", 
         "GO_Molecular_Function_2025", 
         "GO_Biological_Process_2025", 
         "KEGG_2026")

input_list <- read.table(file_input_list, sep = "\t", header = T, 
                         check.names = F, quote = "")

list <- split(input_list$genes, input_list$direction)

df <- lapply(list, function(x) {
  enrichr(x, dbs)
})

getEnrichment(df$UP, "UP")
getEnrichment(df$DOWN, "DOWN")






