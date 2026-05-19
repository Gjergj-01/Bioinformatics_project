# Heatmap

get_plots <- function(data, results, direction) {
  
  test <- grepl('TCGA-\\w+-\\w+-1\\d', colnames(data))
  condition <- ifelse(test, "normal", "cancer")
  
  annotation_col <- data.frame(condition = condition)
  rownames(annotation_col) <- colnames(data)
  
  annotation_row <- data.frame(direction = results$direction)
  row.names(annotation_row) <- row.names(results)
  
  vect_color_col <- c("green", "orange")
  names(vect_color_col) <- unique(condition)
  
  vect_color_row <- c("red", "cyan")
  names(vect_color_row) <- unique(direction)
  annotation_colors <- list(condition = vect_color_col, direction = vect_color_row)
  
  # scale = "row"  → Normalizing with the Z-score
  
  pheatmap(data, scale = "row",
           border_color = NA, 
           cluster_cols = T, 
           cluster_rows = T, 
           clustering_distance_rows = "correlation", 
           clustering_distance_cols = "correlation", 
           clustering_method = "average", 
           annotation_col = annotation_col, 
           annotation_row = annotation_row,
           annotation_colors = annotation_colors, 
           color = colorRampPalette(colors = c("blue", "blue3", "black", "yellow", "yellow3"))(100), 
           show_rownames = F, 
           show_colnames = F, 
           cutree_cols = 2, 
           cutree_rows = 2, 
           width = 10, height = 10,
           filename = "plots/DEGHeatMap.png")
  
  print("Done")
  
}