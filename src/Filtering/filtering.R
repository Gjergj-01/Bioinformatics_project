############################################################
# STEP 2. Filtering
############################################################

# In this file we compute the (log) FOLD CHANGE, which is 
# a way of quantifying the variation of gene expression 
# between NORMAL and CANCER condition

# To do so we need to:
# 1. compute the mean of the cancer sample
# 2. the mean of normal sample
# 3. subtract them
# the result will give us the fold change

filter_data <- function(dataC, dataN, data, genes, paired, thr_FC, thr_pval) {
  meanC <- rowMeans(dataC, na.rm = T) # na.rm = T to handle NA values
  meanN <- rowMeans(dataN, na.rm = T)
  logFC <- meanC - meanN
  
  
  # Create (or check) directory where to save the plots
  dirPlots <- "plots/"
  
  if (!dir.exists(dirPlots)) {
    dir.create(dirPlots)
  } else {
    print(paste("The directory", dirPlots, "already exists"))
  }
  
  dirFiltering <- paste0(dirPlots, "Filtering/")
  
  if (!dir.exists(dirFiltering)) {
    dir.create(dirFiltering)
  } else {
    print(paste("The directory", dirFiltering, "already exists"))
  }
  
  png(paste0(dirFiltering, "FC_log_distribution.png"), width = 800, height = 600, res = 100)
  hist(logFC, 
       main = "FC (logaritmic) distribution", breaks = 100, 
       xlab = "log2FC", ylab = "Frequancy", col = "red")
  
  dev.off()
  
  # p-value computation 
  # we compute the pvalue to asses the significance of the variation in gene expression
  # that we quantified computing the fold-change
  N <- ncol(dataN)
  M <- ncol(dataC)
  
  # Since we have 57 samples (so more than 30) by the CENTRAL LIMIT THEOREM
  # we can assume that data is normally distributed, and so we can apply the t-test
  
  pval <- apply(data, 1, function(x) {
    res <- t.test(x[1:N], x[(N+1):(M+N)], paired = paired)
    pval <- res$p.value
  })
  
  
  # Multiple-testing problem → Need to adjust the p-value. 
  # We use the FDR (False Discovery Rate method)
  pval_adj <- p.adjust(pval, method = "fdr")
  
  # volcano plot before filtering
  png(paste0(dirFiltering, "volcano_before_filtering.png"), width = 800, height = 600, res = 100)
  
  plot(logFC, -log10(pval_adj), 
       main = "Volcano plot before filtering", 
       xlab = "log2 fold change", 
       ylab = "-log10 (p-value)")
  
  abline(v = c(-log2(thr_FC), log2(thr_FC)), lty = 2, lwd = 4, col = "red")
  abline(h = -log10(thr_pval), lty = 2, lwd = 4, col = "blue")
  
  dev.off()
  
  # above the blue line statistically significant 
  # outside the red lines, above the log FC threshold
  
  # filtering w.r.t. the Fold Change
  ind <- which(abs(logFC) < log2(thr_FC))
  
  if (length(ind) > 0) {
    data <- data[-ind, ]
    dataC <- dataC[-ind, ]
    dataN <- dataN[-ind, ]
    genes <- genes[-ind] 
    logFC <- logFC[-ind]
    pval <- pval[-ind] 
    pval_adj <- pval_adj[-ind]
  }
  
  rm(ind)
  
  # filtering w.r.t. the p-value
  ind <- which(pval_adj >= thr_pval)
  
  if (length(ind) > 0) {
    
    data <- data[-ind, ]
    dataC <- dataC[-ind, ]
    dataN <- dataN[-ind, ]
    genes <- genes[-ind]
    logFC <- logFC[-ind]
    pval <- pval[-ind]  
    pval_adj <- pval_adj[-ind]
  }
  
  rm(ind)
  
  png(paste0(dirFiltering, "volcano_after_filtering.png"), width = 800, height = 600, res = 100)
  
  plot(logFC, -log10(pval_adj), # → need to transform the p-vlaue for visualization (so we plot -log10(pval_adj))
       main = "Volcano plot after filtering", 
       xlab = "log2 fold change", 
       ylab = "-log10 (pvalue)")
  
  abline(v = c(-log2(thr_FC), log2(thr_FC)), lty = 2, lwd = 4, col = "red")
  abline(h = -log10(thr_pval), lty = 2, lwd = 4, col = "blue")
  
  dev.off()
  
  print("All fine after the filtering and the volcano plot")
  
  # Compute the number of genes that were "UP" and "DOWN" regulated
  direction <- ifelse(logFC > 0, "UP", "DOWN")
  table(direction)
  
  png(paste0(dirFiltering, "Number_DEGs.png"), width = 800, height = 600, res = 100)
  barplot(table(direction), 
          col = c("steelblue", "orange"), 
          main = "Number of Differentially Expressed Genes", 
          xlab = "Direction",
          ylab = "Gene count", 
          las = 1)
  
  dev.off()
  
  print("All fine after the bar plot")
  
  # direction
  # DOWN   UP 
  # 1022  898 
  
  return (list(
    genes = genes,
    data = data, 
    logFC = logFC, 
    pval = pval, 
    pval_adj = pval_adj
  ))
  
}