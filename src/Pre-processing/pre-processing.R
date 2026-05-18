perform_preProcessing <- function(prc_IQR, thr_FC, thr_pval) {
  ##########################################################
  # Import the Data
  
  path = "data/matrix_RNAseq_LUAD.txt"
  tmp <- read.table(path, header = T, sep = "\t", check.names = F, row.names = 1, quote = "", nrows = 10)
  classes <- sapply(tmp, class)
  
  tmp <- read.table(path, header = T, sep = "\t", check.names = F, row.names = 1, quote = "", colClasses = classes)
  dim(tmp) # 56602   594
  
  genes <- rownames(tmp)
  pz <- colnames(tmp)
  
  # Separate between normal and cancer samples 
  pzN <- grep("TCGA-\\w+-\\w+-1\\d", pz, value = TRUE)
  pzC <- grep("TCGA-\\w+-\\w+-0\\d", pz, value = TRUE)
  
  # remove duplicates
  pzN <- pzN[!duplicated(str_extract(pzN, "TCGA-\\w+-\\w+"))]
  pzC <- pzC[!duplicated(str_extract(pzC, "TCGA-\\w+-\\w+"))]
  
  nameN <- str_extract(pzN, "TCGA-\\w+-\\w+")
  nameC <- str_extract(pzC, "TCGA-\\w+-\\w+")
  
  # compute the common patients
  common_pz <- intersect(nameN, nameC)
  
  pzN_com <- unlist(lapply(common_pz, function(x) {grep(x, pzN, value = TRUE)}))
  pzC_com <- unlist(lapply(common_pz, function(x) {grep(x, pzC, value = TRUE)}))
  
  # We go back to the original matrix and retrieve the full data
  dataN <- tmp[, pzN_com]
  dataC <- tmp[, pzC_com]
  
  data <- cbind(dataN, dataC)
  pz_com <- colnames(data)
  
  # clear the memory
  rm(tmp, pz, nameN, nameC, pzN, pzC, common_pz, classes)
  
  
  #############################################################
  # STEP 1.1 Pre-processing: Log of the data
  #############################################################
  
  # We apply the log2 to the matrix to reduce the high variability of the data
  
  dataN <- log2(dataN + 1)
  dataC <- log2(dataC + 1)
  data <- log2(data + 1)
  
  
  ############################################################
  # STEP 1.2 Pre-processing: IQR
  ############################################################
  
  dirPlots <- "plots/"
  
  if (!dir.exists(dirPlots)) {
    dir.create(dirPlots)
  } else {
    print(paste("The directory", dirPlots, "already exists"))
  }
  
  dirPreProcessing <- paste0(dirPlots, "Pre-processing/")
  
  if (!dir.exists(dirPreProcessing)) {
    dir.create(dirPreProcessing)
  } else {
    print(paste("The directory", dirPreProcessing, "already exists"))
  }
  
  
  # IQR: Interquartile range
  # It refers to values of the 25-th and 75-th percentile
  
  # When there are outliers in the data it is more appropriate to compute the IQR
  
  iqr <- apply(data, 1, IQR) #  '1' stands for row. So we compute the iqr for each row
  thr_prc <- quantile(iqr, prc_IQR)
  
  # Save the histogram as a png image
  png(paste0(dirPreProcessing, "iqr_histogram.png"), width = 800, height = 600, res = 100)
  
  hist(iqr, 
       main = "IQR frequency distribution", breaks = 100, 
       xlab = "IQR value", ylab = "Frequency", col = "blue")
  
  abline(v = thr_prc, lty = 2, lwd = 4, col = "red")
  
  dev.off()
  
  # From the plot we can see that most of the genes have IQR zero so we remove them
  # since they don't provide any useful information
  
  ind <- which(iqr <= thr_prc)
  
  dataN <- dataN[-ind, ]
  dataC <- dataC[-ind, ]
  data <- data[-ind, ]
  genes <- genes[-ind]
  
  rm(ind)
  
  return(list(
    dataC = dataC, 
    dataN = dataN, 
    data = data,
    genes = genes, 
    pzN_com = pzN_com, 
    pzC_com = pzC_com))
}







