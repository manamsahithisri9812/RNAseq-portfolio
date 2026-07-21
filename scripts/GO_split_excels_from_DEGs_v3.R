#!/usr/bin/env Rscript
# ============================================================
# GO_split_excels_from_DEGs_v3.R
#
# Changes vs v2:
#   - Dotplot: keep the SAME palette style as before (color by p.adjust, red->blue).
#   - Barplot: NO p.adjust coloring. Bars are single color:
#       * UP sheets  -> red
#       * DOWN sheets-> blue
#     And barplots show Count labels (like your example).
#   - Plots show TOP 20 terms only.
#   - X-axis = Fold Enrichment (GeneRatio / BgRatio).
#   - Wrapped labels + dynamic height to avoid overlap.
#
# Outputs:
#   - <input>_GO_BP.xlsx, <input>_GO_CC.xlsx, <input>_GO_MF.xlsx
#   - <input>_GO_plots/  (dot + bar, top 20)
#
# EDIT ONLY:
#   excel_file
# ============================================================

rm(list = ls())

suppressPackageStartupMessages(library(readxl))
suppressPackageStartupMessages(library(openxlsx))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(clusterProfiler))
suppressPackageStartupMessages(library(org.Mm.eg.db))
suppressPackageStartupMessages(library(stringr))

# --------------------------
# USER SETTINGS
# --------------------------
excel_file <- "sub_Q_GO_inputs.xlsx"
background_sheet <- "background"

top_n <- 20
wrap_width <- 35

# GO cutoffs
p_cut <- 0.05
q_cut <- 0.25
min_gs_size <- 10
max_gs_size <- 500

# Colors for bar plots (match your preference)
bar_color_up <- "#8B0000"   # dark red
bar_color_down <- "#003399" # deep blue

# Dotplot palette (KEEP)
dot_low <- "red"
dot_high <- "blue"

# --------------------------
# FIXED SETTINGS
# --------------------------
OrgDb <- org.Mm.eg.db
gene_id_type <- "SYMBOL"

# --------------------------
# Helpers
# --------------------------
pick_col <- function(df, candidates) {
  hit <- candidates[candidates %in% names(df)]
  if (length(hit) == 0) return(NULL)
  hit[1]
}

safe_tab <- function(x) substr(gsub("[^A-Za-z0-9_]", "_", x), 1, 31)

ratio_to_num <- function(r) {
  parts <- strsplit(as.character(r), "/", fixed = TRUE)
  vapply(parts, function(p) {
    if (length(p) != 2) return(NA_real_)
    num <- suppressWarnings(as.numeric(p[1]))
    den <- suppressWarnings(as.numeric(p[2]))
    if (!is.finite(num) || !is.finite(den) || den == 0) return(NA_real_)
    num / den
  }, numeric(1))
}

run_go <- function(genes, universe, ont) {
  genes <- unique(na.omit(as.character(genes)))
  universe <- unique(na.omit(as.character(universe)))
  if (length(genes) < 5) return(NULL)

  suppressWarnings(
    enrichGO(
      gene          = genes,
      universe      = universe,
      OrgDb         = OrgDb,
      keyType       = gene_id_type,
      ont           = ont,
      pAdjustMethod = "BH",
      pvalueCutoff  = p_cut,
      qvalueCutoff  = q_cut,
      minGSSize     = min_gs_size,
      maxGSSize     = max_gs_size,
      readable      = TRUE
    )
  )
}

write_res <- function(wb, obj, tabname) {
  tabname <- safe_tab(tabname)
  openxlsx::addWorksheet(wb, tabname)
  if (is.null(obj) || nrow(as.data.frame(obj)) == 0) {
    openxlsx::writeData(wb, tabname, data.frame(note="No significant GO terms"))
  } else {
    openxlsx::writeData(wb, tabname, as.data.frame(obj), withFilter = TRUE)
  }
}

make_plot_df <- function(obj) {
  if (is.null(obj)) return(NULL)
  df <- as.data.frame(obj)
  if (nrow(df) == 0) return(NULL)

  df <- df[order(df$p.adjust, df$pvalue), , drop = FALSE]
  df <- head(df, top_n)

  gene_ratio <- ratio_to_num(df$GeneRatio)
  bg_ratio   <- ratio_to_num(df$BgRatio)
  df$FoldEnrichment <- gene_ratio / bg_ratio

  df$DescriptionWrap <- stringr::str_wrap(df$Description, width = wrap_width)
  df$DescriptionWrap <- factor(df$DescriptionWrap, levels = rev(unique(df$DescriptionWrap)))

  df
}

plot_height <- function(n) max(6, min(14, 2 + n * 0.32))

save_dotplot_keep_palette <- function(df, title, out_base) {
  if (is.null(df)) return()
  h <- plot_height(nrow(df))

  p <- ggplot(df, aes(x = FoldEnrichment, y = DescriptionWrap)) +
    geom_point(aes(size = Count, color = p.adjust), alpha = 0.9) +
    scale_color_continuous(low = dot_low, high = dot_high) +
    labs(
      title = title,
      x = "Fold Enrichment",
      y = NULL,
      color = "p.adjust",
      size = "Count"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = element_text(size = 10),
      panel.grid.major.y = element_blank()
    )

  ggsave(paste0(out_base, "_dot.png"), p, width = 9, height = h, dpi = 300)
  ggsave(paste0(out_base, "_dot.pdf"), p, width = 9, height = h)
}

save_barplot_count_singlecolor <- function(df, title, out_base, bar_color) {
  if (is.null(df)) return()
  h <- plot_height(nrow(df))

  # Label positions
  df$label_x <- df$FoldEnrichment

  p <- ggplot(df, aes(x = FoldEnrichment, y = DescriptionWrap)) +
    geom_col(fill = bar_color, alpha = 0.95) +
    geom_text(aes(label = Count), hjust = -0.15, size = 3.5) +
    labs(
      title = title,
      x = "Fold Enrichment",
      y = NULL
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = element_text(size = 10),
      panel.grid.major.y = element_blank()
    ) +
    coord_cartesian(clip = "off") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.15)))

  ggsave(paste0(out_base, "_bar.png"), p, width = 9, height = h, dpi = 300)
  ggsave(paste0(out_base, "_bar.pdf"), p, width = 9, height = h)
}

# --------------------------
# Read Excel
# --------------------------
if (!file.exists(excel_file)) stop("Excel file not found: ", excel_file)

sheets <- readxl::excel_sheets(excel_file)
if (!(background_sheet %in% sheets)) stop("Background sheet not found: ", background_sheet)

bg_df <- readxl::read_excel(excel_file, sheet = background_sheet)
bg_gene_col <- pick_col(bg_df, c("gene","gene_name","symbol","id"))
if (is.null(bg_gene_col)) stop("No gene column in background sheet.")
universe <- unique(na.omit(bg_df[[bg_gene_col]]))

deg_sheets <- setdiff(sheets, background_sheet)
deg_sheets <- deg_sheets[grepl("_UP$|_DOWN$", deg_sheets)]
if (length(deg_sheets) == 0) stop("No *_UP/_DOWN sheets found.")

prefix <- tools::file_path_sans_ext(basename(excel_file))
out_bp <- paste0(prefix, "_GO_BP.xlsx")
out_cc <- paste0(prefix, "_GO_CC.xlsx")
out_mf <- paste0(prefix, "_GO_MF.xlsx")

plot_dir <- paste0(prefix, "_GO_plots")
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

wb_bp <- openxlsx::createWorkbook()
wb_cc <- openxlsx::createWorkbook()
wb_mf <- openxlsx::createWorkbook()

for (sh in deg_sheets) {

  df <- readxl::read_excel(excel_file, sheet = sh)
  gene_col <- pick_col(df, c("gene","gene_name","symbol","id"))
  if (is.null(gene_col)) next
  genes <- unique(na.omit(df[[gene_col]]))

  ego_bp <- run_go(genes, universe, "BP")
  ego_cc <- run_go(genes, universe, "CC")
  ego_mf <- run_go(genes, universe, "MF")

  write_res(wb_bp, ego_bp, paste0(sh, "_BP"))
  write_res(wb_cc, ego_cc, paste0(sh, "_CC"))
  write_res(wb_mf, ego_mf, paste0(sh, "_MF"))

  base <- file.path(plot_dir, safe_tab(sh))

  is_up <- grepl("_UP$", sh)
  bar_color <- if (is_up) bar_color_up else bar_color_down

  df_bp <- make_plot_df(ego_bp)
  df_cc <- make_plot_df(ego_cc)
  df_mf <- make_plot_df(ego_mf)

  save_dotplot_keep_palette(df_bp, paste0(sh, " — GO BP (Top ", top_n, ")"), paste0(base, "_BP"))
  save_dotplot_keep_palette(df_cc, paste0(sh, " — GO CC (Top ", top_n, ")"), paste0(base, "_CC"))
  save_dotplot_keep_palette(df_mf, paste0(sh, " — GO MF (Top ", top_n, ")"), paste0(base, "_MF"))

  save_barplot_count_singlecolor(df_bp, paste0(sh, " — GO BP (Top ", top_n, ")"), paste0(base, "_BP"), bar_color)
  save_barplot_count_singlecolor(df_cc, paste0(sh, " — GO CC (Top ", top_n, ")"), paste0(base, "_CC"), bar_color)
  save_barplot_count_singlecolor(df_mf, paste0(sh, " — GO MF (Top ", top_n, ")"), paste0(base, "_MF"), bar_color)
}

openxlsx::saveWorkbook(wb_bp, out_bp, overwrite = TRUE)
openxlsx::saveWorkbook(wb_cc, out_cc, overwrite = TRUE)
openxlsx::saveWorkbook(wb_mf, out_mf, overwrite = TRUE)

cat("ALL FINISHED\n")
cat("BP:", normalizePath(out_bp), "\n")
cat("CC:", normalizePath(out_cc), "\n")
cat("MF:", normalizePath(out_mf), "\n")
cat("Plots:", normalizePath(plot_dir), "\n")
