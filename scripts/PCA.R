library(readxl)
library(DESeq2)
library(ggplot2)
library(ggrepel)
library(dplyr)

# =========================
# 1. INPUT FILE
# =========================
input_file <- "secETPvssecNG_NO_VC4_full.xlsx"
sheet_name <- 1

# =========================
# 2. READ DATA
# =========================
df <- read_excel(input_file, sheet = sheet_name)

cat("Columns in file:\n")
print(colnames(df))

# =========================
# 3. SAMPLE COUNT COLUMNS
# =========================
count_cols <- c(
"VC16_count",
"VC17_count",
"VC18_count",
"VC21_count",
"VC22_count",
"VC23_count",
"VC24_count",
"VC25_count",
"VC26_count",
"VC27_count"
)

missing_cols <- setdiff(count_cols, colnames(df))
if (length(missing_cols) > 0) {
stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# =========================
# 4. FIND GENE ID COLUMN
# =========================
possible_gene_cols <- c("gene_id", "Gene ID", "GeneID", "ENSEMBL", "ensembl_gene_id")
gene_id_col <- intersect(possible_gene_cols, colnames(df))

if (length(gene_id_col) == 0) {
stop("Could not find gene ID column.")
}

gene_id_col <- gene_id_col[1]
cat("Using gene ID column:", gene_id_col, "\n")

# =========================
# 5. PREPARE COUNT MATRIX
# =========================
count_df <- df[, c(gene_id_col, count_cols)]

count_mat <- as.data.frame(count_df)
rownames(count_mat) <- count_mat[[gene_id_col]]
count_mat[[gene_id_col]] <- NULL

count_mat <- as.matrix(count_mat)
mode(count_mat) <- "numeric"
count_mat <- round(count_mat)

# clean rows
keep <- !is.na(rownames(count_mat)) & rownames(count_mat) != ""
count_mat <- count_mat[keep, , drop = FALSE]
count_mat <- count_mat[!duplicated(rownames(count_mat)), , drop = FALSE]

cat("Count matrix dimensions:\n")
print(dim(count_mat))

# =========================
# 6. SAMPLE METADATA
# =========================
sample_info <- data.frame(
sample = count_cols,
group = c(
"secETP", # VC16
"secNG", # VC17
"secETP", # VC18
"secNG", # VC21
"secNG", # VC22
"secETP", # VC23
"secETP", # VC24
"secNG", # VC25
"secNG", # VC26
"secETP" # VC27
),
stringsAsFactors = FALSE
)

rownames(sample_info) <- sample_info$sample
sample_info$group <- factor(sample_info$group, levels = c("secNG", "secETP"))

print(sample_info)

# =========================
# 7. BUILD DESEQ OBJECT
# =========================
dds <- DESeqDataSetFromMatrix(
countData = count_mat,
colData = sample_info,
design = ~ group
)

# minimal filtering (important for PCA stability)
dds <- dds[rowSums(counts(dds)) > 1, ]

cat("After filtering:\n")
print(dim(dds))

# =========================
# 8. TRANSFORMATION
# =========================
vsd <- vst(dds, blind = TRUE)

# =========================
# 9. PCA USING plotPCA
# =========================
pcaData <- plotPCA(
vsd,
intgroup = "group",
returnData = TRUE,
ntop = 500
)

percentVar <- round(100 * attr(pcaData, "percentVar"))

# add labels
pcaData$sample <- rownames(pcaData)
pcaData$sample_label <- gsub("_count", "", pcaData$sample)

print(pcaData)
print(percentVar)

# =========================
# 10. COLORS (MATCH FIGURE)
# =========================
custom_colors <- c(
"secNG" = "#D9D0C1", # bone
"secETP" = "#B8860B" # dark yellow / mustard
)

# =========================
# 11. FINAL PCA PLOT
# =========================
p <- ggplot(pcaData, aes(PC1, PC2, label = sample_label)) +
geom_point(
aes(fill = group),
size = 4,
shape = 21, # allows fill + border
color = "black", # black border
stroke = 1
) +
geom_text_repel(
aes(color = group),
size = 4,
max.overlaps = 50
) +
scale_fill_manual(values = custom_colors) +
scale_color_manual(values = custom_colors) +
xlab(paste0("PC1: ", percentVar[1], "%")) +
ylab(paste0("PC2: ", percentVar[2], "%")) +
theme_classic(base_size = 14) +
theme(
axis.title = element_text(face = "bold"),
axis.text = element_text(color = "black"),
legend.title = element_blank(),
legend.text = element_text(size = 12)
)

print(p)

# =========================
# 12. SAVE OUTPUT
# =========================
ggsave("PCA_secETP_vs_secNG_FINAL.pdf", p, width = 7, height = 5)
ggsave("PCA_secETP_vs_secNG_FINAL.png", p, width = 7, height = 5, dpi = 300)

cat("\nDone ✅ Final PCA saved.\n")