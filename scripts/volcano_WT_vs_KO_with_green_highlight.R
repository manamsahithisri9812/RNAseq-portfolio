library(readxl)
library(ggplot2)
library(dplyr)
library(ggrepel)

# Read data
df <- read_excel("all_compare_kasia.xlsx")

# Ensure proper data types
df$KO_LPSvsWT_LPS_log2FoldChange <- as.numeric(df$KO_LPSvsWT_LPS_log2FoldChange)
df$KO_LPSvsWT_LPS_padj <- as.numeric(df$KO_LPSvsWT_LPS_padj)

# Remove NAs
df <- df[!is.na(df$KO_LPSvsWT_LPS_log2FoldChange) & !is.na(df$KO_LPSvsWT_LPS_padj), ]

# Cap x-axis extreme values for display
df <- df[abs(df$KO_LPSvsWT_LPS_log2FoldChange) <= 20, ]

# Categorize
df$Significance <- "Not Significant"
df$Significance[df$KO_LPSvsWT_LPS_padj < 0.05 & df$KO_LPSvsWT_LPS_log2FoldChange > 1] <- "Upregulated"
df$Significance[df$KO_LPSvsWT_LPS_padj < 0.05 & df$KO_LPSvsWT_LPS_log2FoldChange < -1] <- "Downregulated"

# Count
up_count <- sum(df$Significance == "Upregulated")
down_count <- sum(df$Significance == "Downregulated")

# Select top 10 genes for labeling
df$logP <- -log10(df$KO_LPSvsWT_LPS_padj)
top_up <- df %>% dplyr::filter(Significance == "Upregulated") %>% dplyr::arrange(dplyr::desc(logP)) %>% head(10)
top_down <- df %>% dplyr::filter(Significance == "Downregulated") %>% dplyr::arrange(dplyr::desc(logP)) %>% head(10)
top_genes <- rbind(top_up, top_down)

# Plot base
p <- ggplot(df, aes(x = KO_LPSvsWT_LPS_log2FoldChange, y = -log10(KO_LPSvsWT_LPS_padj), color = Significance)) +
  geom_point(alpha = 0.8, size = 1.5) +
  scale_color_manual(
    values = c("Upregulated" = "red", "Downregulated" = "blue", "Not Significant" = "grey"),
    breaks = c("Downregulated", "Not Significant", "Upregulated"),
    guide = guide_legend(override.aes = list(size = 4))
  ) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey30") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey30") +
  ggrepel::geom_text_repel(data = top_genes, aes(label = gene_name), size = 4, max.overlaps = 50)

# OPTIONAL: label chosen genes too (uncomment to use)
# 1) Put the symbols you want to highlight here:
#highlight_genes <- c("Fst")  # e.g. c("Gucy2c","Adipoq")

# 2) Subset once; harmless if none are present
#hl_df <- subset(df, gene_name %in% highlight_genes)

# 3) Add a green point and label on top of the base scatter
#if (nrow(hl_df) > 0) {
  #p <- p +
    #geom_point(
      #data = hl_df,
      #aes(x = KO_LPSvsWT_LPS_log2FoldChange, y = -log10(KO_LPSvsWT_LPS_lpadj)),
      #inherit.aes = FALSE,
      #color = "green3", size = 3.5, alpha = 0.95) }

# Continue building p exactly as in your master script
p <- p +
  scale_y_continuous(limits = c(0, 20)) +
  labs(
    title = "volcano: KO_LPSvsWT_LPS",
    x = expression(log[2](Fold~Change)),
    y = expression(-log[10](p-adj))
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5)
  ) +
  annotate("text", x = 2, y = 20, label = paste0("Up:\n", up_count), color = "red", size = 6) +
  annotate("text", x = -2.5, y = 20, label = paste0("Down:\n", down_count), color = "blue", size = 6)

# Save
ggsave("volcano_KO_LPSvsWT_LPS.pdf", plot = p, width = 7, height = 9)
ggsave("volcano_KO_LPSvsWT_LPS.png", plot = p, width = 7, height = 9, dpi = 300)
