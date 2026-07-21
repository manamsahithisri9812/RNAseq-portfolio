suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

if (!requireNamespace("colorspace", quietly = TRUE)) install.packages("colorspace")
library(colorspace)

# ==========================
# USER SETTINGS
# ==========================
infile <- "heatmap_input_GO_allgenes.xlsx"
out_dir <- "FINAL_combined_continuous_pathwaystrip_v2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

sheets_to_plot <- c(
  "TGvsCon_up_allgenes",
  "TGvsCon_down_allgenes",
  "fpkm_up_allgenes",
  "fpkm_down_allgenes"
)

sheet_titles <- c(
  TGvsCon_up_allgenes   = "Up-regulated genes and pathways in TG vs Con",
  TGvsCon_down_allgenes = "Down-regulated genes and pathways in TG vs Con",
  fpkm_up_allgenes      = "Up-regulated genes and pathways (FPKM-based) in TG vs Con",
  fpkm_down_allgenes    = "Down-regulated genes and pathways (FPKM-based) in TG vs Con"
)

# Heatmap colors (bright, like your example)
col_fun <- colorRamp2(
  c(-2, -1, 0, 1, 2),
  c("#0047FF", "#00C8FF", "#FFE600", "#FF9F00", "#E10600")
)

safe_name <- function(x) gsub("[^A-Za-z0-9_\\-]+", "_", x)

# ==========================
# MAIN LOOP
# ==========================
for (sheet_name in sheets_to_plot) {

  message("Plotting: ", sheet_name)
  df <- read_excel(infile, sheet = sheet_name)

  # ---- Required column ----
  if (!("pathway_description" %in% colnames(df))) {
    stop("Missing pathway_description in sheet: ", sheet_name)
  }

  # ---- CLEAN pathway strings (prevents accidental 'every row different') ----
  df$pathway_description <- df$pathway_description |>
    as.character() |>
    trimws() |>
    gsub("\\s+", " ", x = _)

  # ---- detect sample columns (your names: Con and TG) ----
  sample_cols <- grep("^(Con|TG)\\d+_fpkm$", colnames(df), value = TRUE)
  con_cols <- sort(grep("^Con\\d+_fpkm$", sample_cols, value = TRUE))
  tg_cols  <- sort(grep("^TG\\d+_fpkm$",  sample_cols, value = TRUE))

  if (length(con_cols) == 0 || length(tg_cols) == 0) {
    stop("Sheet ", sheet_name, " must contain Con*_fpkm and TG*_fpkm columns.")
  }
  mat_cols <- c(con_cols, tg_cols)

  # ---- ranking columns (optional) ----
  has_pathway_rank <- "pathway_rank" %in% colnames(df)
  has_gene_rank <- "gene_rank_in_pathway" %in% colnames(df)

  df2 <- df %>%
    mutate(
      pathway_rank = if (has_pathway_rank) as.integer(pathway_rank) else NA_integer_,
      gene_rank_in_pathway = if (has_gene_rank) as.integer(gene_rank_in_pathway) else NA_integer_
    )

  # ---- Create a stable pathway order even if pathway_rank is missing ----
  if (has_pathway_rank && any(!is.na(df2$pathway_rank))) {
    pathway_levels <- df2 %>%
      distinct(pathway_rank, pathway_description) %>%
      arrange(pathway_rank) %>%
      pull(pathway_description)
  } else {
    # order by first appearance in the sheet
    pathway_levels <- unique(df2$pathway_description)
    df2$pathway_rank <- match(df2$pathway_description, pathway_levels)
  }

  pathway_levels <- unique(pathway_levels)
  pathway_f <- factor(df2$pathway_description, levels = pathway_levels)

  # ---- FORCE row order = pathway block -> gene rank (or input order) ----
  if (has_gene_rank && any(!is.na(df2$gene_rank_in_pathway))) {
    df2 <- df2 %>% arrange(pathway_rank, gene_rank_in_pathway)
  } else {
    df2 <- df2 %>% arrange(pathway_rank)
  }

  # rebuild factor after ordering
  pathway_f <- factor(df2$pathway_description, levels = pathway_levels)

  # ---- matrix ----
  mat <- as.matrix(df2[, mat_cols])
  mode(mat) <- "numeric"
  mat[is.na(mat)] <- 0

  # ---- z-score across samples per gene ----
  mat_log <- log2(mat + 1)
  mat_z <- t(scale(t(mat_log)))
  mat_z[is.na(mat_z)] <- 0

  # ---- DISTINCT pathway colors (more contrast than Set 3) ----
  n_pw <- length(levels(pathway_f))

  # Option A (recommended): high-contrast qualitative palette
  pw_cols <- setNames(colorspace::qualitative_hcl(n_pw, palette = "Dark 3"),
                      levels(pathway_f))

  # If you still want EVEN MORE contrast, comment the line above and use this instead:
  # pw_cols <- setNames(colorspace::rainbow_hcl(n_pw, c = 110, l = 55),
  #                     levels(pathway_f))

  # ---- Pathway strip WITHOUT borders (no “break every gene” look) ----
  ra <- rowAnnotation(
    Pathway = pathway_f,
    col = list(Pathway = pw_cols),
    show_annotation_name = FALSE,
    # remove borders between rows so it looks like solid blocks
    annotation_legend_param = list(nrow = min(30, n_pw)),
    gp = gpar(col = NA),
    border = FALSE,
    simple_anno_size = unit(2.8, "mm")
  )

  # ---- dynamic sizing ----
  n_rows <- nrow(mat_z)
  pdf_h <- max(9, min(40, 8 + n_rows * 0.02))
  png_h <- max(2600, min(12000, 2400 + n_rows * 5))

  plot_title <- sheet_titles[[sheet_name]]
  if (is.null(plot_title) || is.na(plot_title)) plot_title <- paste0("Combined pathways: ", sheet_name)

  # ---- HEATMAP: continuous, no split, no gene names, no top group bar ----
  ht <- Heatmap(
    mat_z,
    name = "Value",
    col = col_fun,
    left_annotation = ra,
    column_title = plot_title,
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_names_gp = gpar(fontsize = 10),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    heatmap_legend_param = list(at = c(-2, -1, 0, 1, 2))
  )

  # ---- save ----
  pdf_path <- file.path(out_dir, paste0(safe_name(sheet_name), ".pdf"))
  png_path <- file.path(out_dir, paste0(safe_name(sheet_name), ".png"))

  pdf(pdf_path, width = 12, height = pdf_h, useDingbats = FALSE)
  draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
  dev.off()

  png(png_path, width = 3600, height = png_h, res = 300)
  draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
  dev.off()

  message("Saved: ", pdf_path)
  message("Saved: ", png_path)
}

message("✅ Done: 4 continuous combined heatmaps with DISTINCT pathway colors + solid pathway strip.")