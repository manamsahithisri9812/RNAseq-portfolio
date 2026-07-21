suppressPackageStartupMessages({
library(ggplot2)
library(dplyr)
})

# assumes you already have `combined` from our steps
# and these exist: WTvsKO_log2FoldChange, WTvsGcgR_log2FoldChange, negLog10Padj_min, pattern
# thresholds:
# lfc_thr, padj_thr

# Color palette (same as your interactive plot)
pattern_colors <- c(
"Up in both" = "#D73027",
"Down in both" = "#4575B4",
"Up only WTvsKO" = "#FC8D59",
"Down only WTvsKO" = "#91BFDB",
"Up only WTvsGcgR" = "#FEE08B",
"Down only WTvsGcgR" = "#D9EF8B",
"Opposite" = "#984EA3",
"Not significant" = "grey80"
)

combined$pattern <- factor(
combined$pattern,
levels = c(
"Up in both","Down in both",
"Up only WTvsKO","Down only WTvsKO",
"Up only WTvsGcgR","Down only WTvsGcgR",
"Opposite","Not significant"
)
)

# Counts to print on plot
tab_pat <- table(combined$pattern)
get_n <- function(x) ifelse(x %in% names(tab_pat), as.integer(tab_pat[[x]]), 0)

count_label <- paste0(
"Thresholds: |log2FC| ≥ ", lfc_thr, ", padj < ", padj_thr, "\n",
"Up both: ", get_n("Up in both"),
" | Down both: ", get_n("Down in both"),
" | Opposite: ", get_n("Opposite"),
" | NS: ", get_n("Not significant")
)

# Make sizes more readable (cap extreme values)
plot_df <- combined %>%
mutate(size_for_plot = pmin(negLog10Padj_min, quantile(negLog10Padj_min, 0.99, na.rm = TRUE)))

# Symmetric axis limits (publication-friendly)
max_lim <- max(abs(plot_df$WTvsKO_log2FoldChange), abs(plot_df$WTvsGcgR_log2FoldChange), na.rm = TRUE)
max_lim <- ceiling(max_lim)

p_pub <- ggplot(plot_df, aes(x = WTvsKO_log2FoldChange, y = WTvsGcgR_log2FoldChange)) +
# threshold lines
geom_hline(yintercept = c(-lfc_thr, 0, lfc_thr), linewidth = 0.35, alpha = 0.6) +
geom_vline(xintercept = c(-lfc_thr, 0, lfc_thr), linewidth = 0.35, alpha = 0.6) +

# points
geom_point(aes(color = pattern, size = size_for_plot), alpha = 0.85) +

# labels
scale_color_manual(values = pattern_colors, drop = FALSE) +
scale_size_continuous(name = "-log10(min padj)", range = c(0.4, 4.2)) +

coord_equal(xlim = c(-max_lim, max_lim), ylim = c(-max_lim, max_lim), expand = FALSE) +

labs(
title = "Dual-comparison differential expression (WTvsLGR-KO vs WTvsGcgR)",
subtitle = "X = WTvsLGR-KO log2FC; Y = WTvsGcgR log2FC; point size = -log10(min adjusted p-value)",
x = "WTvsLGR-KO log2FoldChange",
y = "WTvsGcgR log2FoldChange",
color = "Pattern"
) +

# counts annotation (top-left)
annotate("text",
x = -max_lim * 0.98, y = max_lim * 0.98,
label = count_label,
hjust = 0, vjust = 1, size = 3.5) +

theme_classic(base_size = 12) +
theme(
plot.title = element_text(face = "bold"),
legend.position = "right"
)

# Save publication outputs
ggsave("PUB_dual_comparison_WTvsKO_vs_WTvsGcgR.pdf", p_pub, width = 7.5, height = 6.5, dpi = 300, useDingbats = FALSE)
ggsave("PUB_dual_comparison_WTvsKO_vs_WTvsGcgR.png", p_pub, width = 7.5, height = 6.5, dpi = 600)

print(p_pub)

cat("\nSaved:\n PUB_dual_comparison_WTvsKO_vs_WTvsGcgR.pdf\n PUB_dual_comparison_WTvsKO_vs_WTvsGcgR.png\n")