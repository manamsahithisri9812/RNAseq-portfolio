suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

# ==========================
# USER SETTINGS
# ==========================
infile <- "heatmap_input_GO_allgenes.xlsx"   # <-- new ALL-GENES input
sheet_name <- "fpkm_down_allgenes"          # change later as needed
out_dir <- paste0("FINAL_heatmaps_", sheet_name)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

transform_mode <- "zscore"   # DO NOT CHANGE (matches paper)

# ==========================
# LOAD DATA
# ==========================
df <- readxl::read_excel(infile, sheet = sheet_name)

# Sample columns
sample_cols <- grep("^(Con|TG|TC)\\d+_fpkm$", colnames(df), value = TRUE)
con_cols <- sort(grep("^Con\\d+_fpkm$", sample_cols, value = TRUE))
tg_cols  <- sort(grep("^TG\\d+_fpkm$",  sample_cols, value = TRUE))
tc_cols  <- sort(grep("^TC\\d+_fpkm$",  sample_cols, value = TRUE))

treat_cols <- if (length(tg_cols) > 0) tg_cols else tc_cols
treat_label <- if (length(tg_cols) > 0) "TG" else "TC"

mat_cols <- c(con_cols, treat_cols)

# Gene label column
gene_col <- if ("gene_name" %in% colnames(df)) "gene_name" else "gene_id"

# ==========================
# EXACT COLOR SCHEME (MATCHES FIGURE)
# ==========================
# Deep blue -> cyan -> yellow -> orange -> red
col_fun <- colorRamp2(
  c(-2, -1, 0, 1, 2),
  c("#0047FF", "#00C8FF", "#FFE600", "#FF9F00", "#E10600")
)

# ==========================
# LOOP OVER PATHWAYS
# ==========================
pathways <- unique(df$pathway_description)

for (pw in pathways) {

  sub <- df %>% filter(pathway_description == pw)

  # Order genes if ranking exists
  if ("gene_rank_in_pathway" %in% colnames(sub)) {
    sub <- sub %>% arrange(as.integer(gene_rank_in_pathway))
  }

  n_genes <- nrow(sub)

  # Auto font scaling (prevents overlap)
  row_font <- case_when(
    n_genes <= 40  ~ 9,
    n_genes <= 70  ~ 8,
    n_genes <= 100 ~ 7,
    n_genes <= 150 ~ 6,
    TRUE           ~ 5
  )

  # Auto height scaling
  pdf_height <- max(6, min(20, 3 + n_genes * 0.08))
  png_height <- max(2000, min(7000, 1200 + n_genes * 40))

  # Build matrix
  mat <- as.matrix(sub[, mat_cols])
  mode(mat) <- "numeric"
  mat[is.na(mat)] <- 0
  rownames(mat) <- make.unique(sub[[gene_col]])

  # Z-score (paper style)
  mat_log <- log2(mat + 1)
  mat_z <- t(scale(t(mat_log)))
  mat_z[is.na(mat_z)] <- 0

  # Column annotation (fixed colors)
  grp <- factor(
    c(rep("Con", length(con_cols)), rep("TG", length(treat_cols))),
    levels = c("Con", "TG")
  )

  ha <- HeatmapAnnotation(
    Group = grp,
    col = list(Group = c("Con" = "#BDBDBD", "TG" = "#000000")),
    annotation_name_side = "left"
  )

  # Heatmap
  ht <- Heatmap(
    mat_z,
    name = "Value",
    col = col_fun,
    top_annotation = ha,
    column_title = pw,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = row_font),
    show_column_names = TRUE,
    column_names_gp = gpar(fontsize = 10),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    heatmap_legend_param = list(
      at = c(-2, -1, 0, 1, 2)
    )
  )

  # Safe filename
  pw_safe <- gsub("[^A-Za-z0-9_]+", "_", substr(pw, 1, 80))

  # PDF
  pdf(file.path(out_dir, paste0(pw_safe, ".pdf")),
      width = 9, height = pdf_height, useDingbats = FALSE)
  draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
  dev.off()

  # PNG
  png(file.path(out_dir, paste0(pw_safe, ".png")),
      width = 2400, height = png_height, res = 300)
  draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
  dev.off()
}

message("✅ All pathway heatmaps generated with paper-matching colors.")