############################################################
# PCA FROM all_compare FILE
# Generates 2 PCA plots:
# 1. SC_Con vs SC_KO
# 2. Vis_Con vs Vis_KO
############################################################

library(readxl)
library(dplyr)
library(ggplot2)
library(vegan)

############################################################
# 1. INPUT FILE
############################################################

input_file <- "all_compare.xlsx"
sheet_name <- 1

############################################################
# 2. READ FILE
############################################################

if (grepl("\\.xlsx$", input_file)) {
  df <- read_excel(input_file, sheet = sheet_name)
} else {
  df <- read.csv(input_file, check.names = FALSE)
}

df <- as.data.frame(df)

cat("File loaded successfully\n")
cat("Rows:", nrow(df), "\n")
cat("Columns:", ncol(df), "\n\n")

cat("Column names:\n")
print(colnames(df))

############################################################
# 3. SELECT EXPRESSION COLUMNS
############################################################
# Change this if your sample columns are counts instead of FPKM.

expr_cols <- grep("_fpkm$|_FPKM$|FPKM$|fpkm$", colnames(df), value = TRUE)

# If your sample columns are count columns, use this instead:
# expr_cols <- grep("_count$|_Count$|count$", colnames(df), value = TRUE)

cat("\nExpression columns detected:\n")
print(expr_cols)

if (length(expr_cols) < 3) {
  stop("Less than 3 expression columns detected. Please check your column names.")
}

############################################################
# 4. FUNCTION TO MAKE PCA PLOT FOR ONE COMPARISON
############################################################

make_pca_plot <- function(df, expr_cols, group1_pattern, group2_pattern,
                          group1_name, group2_name, output_prefix) {
  
  ############################################################
  # Select columns for this comparison
  ############################################################
  
  selected_cols <- expr_cols[
    grepl(group1_pattern, expr_cols, ignore.case = TRUE) |
      grepl(group2_pattern, expr_cols, ignore.case = TRUE)
  ]
  
  cat("\n====================================================\n")
  cat("Running PCA for:", output_prefix, "\n")
  cat("Selected columns:\n")
  print(selected_cols)
  cat("====================================================\n")
  
  if (length(selected_cols) < 3) {
    stop(paste("Not enough sample columns found for", output_prefix))
  }
  
  ############################################################
  # Create expression matrix
  ############################################################
  
  expr_mat <- df[, selected_cols]
  expr_mat <- as.data.frame(lapply(expr_mat, function(x) as.numeric(as.character(x))))
  
  if ("gene_name" %in% colnames(df)) {
    rownames(expr_mat) <- make.unique(as.character(df$gene_name))
  } else if ("gene_id" %in% colnames(df)) {
    rownames(expr_mat) <- make.unique(as.character(df$gene_id))
  } else {
    rownames(expr_mat) <- paste0("gene_", seq_len(nrow(expr_mat)))
  }
  
  expr_mat <- expr_mat[rowSums(is.na(expr_mat)) < ncol(expr_mat), ]
  expr_mat[is.na(expr_mat)] <- 0
  
  ############################################################
  # Log transform and remove non-variable genes
  ############################################################
  
  expr_log <- log2(expr_mat + 1)
  
  gene_var <- apply(expr_log, 1, var)
  expr_log <- expr_log[gene_var > 0, ]
  
  cat("Genes used for PCA:", nrow(expr_log), "\n")
  
  ############################################################
  # Run PCA
  ############################################################
  
  pca <- prcomp(t(expr_log), scale. = TRUE)
  
  pca_df <- as.data.frame(pca$x)
  pca_df$sample <- rownames(pca_df)
  
  pca_df$sample_clean <- gsub("_fpkm$|_FPKM$|FPKM$|fpkm$", "", pca_df$sample)
  pca_df$sample_clean <- gsub("_count$|_Count$|count$", "", pca_df$sample_clean)
  
  ############################################################
  # Assign groups
  ############################################################
  
  pca_df$group <- case_when(
    grepl(group1_pattern, pca_df$sample, ignore.case = TRUE) ~ group1_name,
    grepl(group2_pattern, pca_df$sample, ignore.case = TRUE) ~ group2_name,
    TRUE ~ "Other"
  )
  
  pca_df$group <- factor(pca_df$group, levels = c(group1_name, group2_name))
  
  print(pca_df[, c("sample", "sample_clean", "group", "PC1", "PC2")])
  
  ############################################################
  # Variance explained
  ############################################################
  
  percent_var <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 2)
  
  x_label <- paste0("PC 1 (", percent_var[1], " %)")
  y_label <- paste0("PC 2 (", percent_var[2], " %)")
  
  ############################################################
  # PERMANOVA for F-value, R-squared, p-value
  ############################################################
  
  dist_mat <- dist(t(expr_log))
  adonis_res <- adonis2(dist_mat ~ group, data = pca_df, permutations = 999)
  
  F_value <- round(adonis_res$F[1], 3)
  R2_value <- round(adonis_res$R2[1], 3)
  p_value <- adonis_res$`Pr(>F)`[1]
  
  p_text <- ifelse(p_value < 0.001, "< 0.001", round(p_value, 3))
  
  stat_label <- paste0(
    "F-value: ", F_value, "\n",
    "R-squared: ", R2_value, "\n",
    "p-value: ", p_text
  )
  
  cat("\nPERMANOVA result for", output_prefix, ":\n")
  print(adonis_res)
  
  ############################################################
  # PCA plot
  ############################################################
  
  p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = group, fill = group)) +
    
    stat_ellipse(
      geom = "polygon",
      alpha = 0.20,
      linewidth = 0,
      type = "norm",
      level = 0.95
    ) +
    
    geom_point(
      size = 3,
      shape = 21,
      stroke = 0.8
    ) +
    
    annotate(
      "text",
      x = Inf,
      y = Inf,
      label = stat_label,
      hjust = 1.05,
      vjust = 1.2,
      size = 4
    ) +
    
    theme_bw(base_size = 13) +
    
    labs(
      title = "Scores Plot",
      x = x_label,
      y = y_label,
      color = "",
      fill = ""
    ) +
    
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      panel.grid.major = element_line(linewidth = 0.3),
      panel.grid.minor = element_blank(),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      legend.position = "right",
      legend.background = element_blank(),
      legend.key = element_blank()
    )
  
  print(p)
  
  ############################################################
  # Save outputs
  ############################################################
  
  ggsave(
    paste0(output_prefix, "_PCA_scores_plot.png"),
    plot = p,
    width = 5.5,
    height = 4.5,
    dpi = 300
  )
  
  ggsave(
    paste0(output_prefix, "_PCA_scores_plot.pdf"),
    plot = p,
    width = 5.5,
    height = 4.5
  )
  
  write.csv(
    pca_df,
    paste0(output_prefix, "_PCA_coordinates.csv"),
    row.names = FALSE
  )
  
  cat("\nSaved files for", output_prefix, "\n")
  
  return(p)
}

############################################################
# 5. RUN PCA 1: SC_Con vs SC_KO
############################################################

p_sc <- make_pca_plot(
  df = df,
  expr_cols = expr_cols,
  group1_pattern = "SC_Con|SC_con|SC.CON|SC.CON",
  group2_pattern = "SC_KO|SC_ko|SC.KO",
  group1_name = "SC_Con",
  group2_name = "SC_KO",
  output_prefix = "SC_Con_vs_SC_KO"
)

############################################################
# 6. RUN PCA 2: Vis_Con vs Vis_KO
############################################################

p_vis <- make_pca_plot(
  df = df,
  expr_cols = expr_cols,
  group1_pattern = "Vis_Con|Vis_con|VIS_Con|VIS_con|Vis.CON",
  group2_pattern = "Vis_KO|Vis_ko|VIS_KO|VIS_ko|Vis.KO",
  group1_name = "Vis_Con",
  group2_name = "Vis_KO",
  output_prefix = "Vis_Con_vs_Vis_KO"
)

cat("\nAll PCA plots completed!\n")