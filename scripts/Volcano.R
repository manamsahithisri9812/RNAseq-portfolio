#!/usr/bin/env Rscript
# ============================================================
# Volcano.R (Reusable)
# - Reads ONE Excel sheet
# - Auto-detects comparisons (prefix_log2FoldChange / prefix_log2FC)
# - Makes volcano plots (PNG + PDF) in "desired" style
# - Writes ONE Excel: <sheet>_DEGs.xlsx with tabs:
#     <comparison>_UP and <comparison>_DOWN
#   Columns: gene, log2FoldChange, pvalue, padj
#
# Change ONLY:
#   excel_file, sheet_name
# ============================================================

rm(list = ls())
cat("Starting volcano script...\n")

suppressPackageStartupMessages(library(readxl))
suppressPackageStartupMessages(library(openxlsx))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(ggrepel))

# --------------------------
# USER SETTINGS (EDIT THESE)
# --------------------------
excel_file <- "all_compare.xlsx"
sheet_name <- "all_compare"

padj_thr <- 0.05
lfc_thr  <- 0.5

label_top_n <- 10

# Plot view window (does NOT change counts; just zooms display)
x_lim <- 10
y_lim <- 15
# --------------------------
# Helpers
# --------------------------
clean_names <- function(x){
  x <- tolower(x)
  x <- gsub("\\s+", "_", x)
  x <- gsub("[^a-z0-9_]", "", x)
  x
}

safe_tab <- function(x) substr(gsub("[^A-Za-z0-9_\\-]+", "_", x), 1, 31)
safe_filename <- function(x) gsub("[^A-Za-z0-9_\\-]+", "_", x)

pick_col <- function(df, candidates) {
  hit <- candidates[candidates %in% names(df)]
  if (length(hit) == 0) return(NULL)
  hit[1]
}

# detect comparison prefixes from *_log2fc or *_log2foldchange variants
get_comparisons <- function(nm){
  log2_cols <- nm[str_detect(nm, "log2fc$|log2foldchange$|log2_fold_change$")]
  if (length(log2_cols) == 0) return(character(0))
  prefixes <- log2_cols |>
    str_replace("_log2foldchange$", "") |>
    str_replace("_log2_fold_change$", "") |>
    str_replace("_log2fc$", "")
  unique(prefixes)
}

first_or_na <- function(x){
  if (length(x) == 0) return(NA_character_)
  x[1]
}

cols_for_prefix <- function(nm, prefix){
  lfc <- nm[nm %in% c(paste0(prefix, "_log2fc"),
                      paste0(prefix, "_log2foldchange"),
                      paste0(prefix, "_log2_fold_change"))]

  pval <- nm[nm %in% c(paste0(prefix, "_pvalue"),
                       paste0(prefix, "_pval"),
                       paste0(prefix, "_p_value"))]

  padj <- nm[nm %in% c(paste0(prefix, "_padj"),
                       paste0(prefix, "_adj_p_value"),
                       paste0(prefix, "_adj_pval"),
                       paste0(prefix, "_fdr"),
                       paste0(prefix, "_qvalue"),
                       paste0(prefix, "_q_value"))]

  list(
    lfc  = first_or_na(lfc),
    pval = first_or_na(pval),
    padj = first_or_na(padj)
  )
}

# --------------------------
# Main
# --------------------------
if (!file.exists(excel_file)) stop("Excel not found: ", excel_file)

df <- readxl::read_excel(excel_file, sheet = sheet_name) |> as.data.frame()
names(df) <- clean_names(names(df))

gene_col <- pick_col(df, c("gene_name","symbol","gene","genes","name","ensembl_gene_id","ensembl","id"))
if (is.null(gene_col)) stop("No gene column detected. Expected gene_name/symbol/gene/ensembl_gene_id.")

comps <- get_comparisons(names(df))
if (length(comps) == 0) stop("No comparisons detected. Need columns like COMP_log2FoldChange or COMP_log2FC.")

out_dir <- paste0("volcano_outputs_", sheet_name)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

deg_excel_out <- file.path(out_dir, paste0(sheet_name, "_DEGs.xlsx"))

wb <- openxlsx::createWorkbook()

cat("Sheet: ", sheet_name, "\n", sep="")
cat("Detected comparisons (from log2FC columns):\n")
cat(paste0("  - ", comps, collapse="\n"), "\n")

skipped <- character(0)
made <- character(0)

for (comp in comps) {

  cols <- cols_for_prefix(names(df), comp)

  if (is.na(cols$lfc))  { skipped <- c(skipped, paste0(comp, " (missing log2FC col)")); next }
  if (is.na(cols$padj)) { skipped <- c(skipped, paste0(comp, " (missing padj/qvalue/fdr col)")); next }

  dat <- df |>
    transmute(
      gene = as.character(.data[[gene_col]]),
      log2FoldChange = suppressWarnings(as.numeric(.data[[cols$lfc]])),
      pvalue = if (!is.na(cols$pval)) suppressWarnings(as.numeric(.data[[cols$pval]])) else NA_real_,
      padj   = suppressWarnings(as.numeric(.data[[cols$padj]]))
    ) |>
    filter(is.finite(log2FoldChange), is.finite(padj), !is.na(padj), padj > 0) |>
    mutate(
      negLog10Padj = -log10(padj),
      Significance = case_when(
        padj < padj_thr & log2FoldChange >=  lfc_thr ~ "Upregulated",
        padj < padj_thr & log2FoldChange <= -lfc_thr ~ "Downregulated",
        TRUE ~ "Not Significant"
      )
    )

  up <- dat |>
    filter(padj < padj_thr, log2FoldChange >= lfc_thr) |>
    arrange(padj, desc(log2FoldChange)) |>
    select(gene, log2FoldChange, pvalue, padj)

  down <- dat |>
    filter(padj < padj_thr, log2FoldChange <= -lfc_thr) |>
    arrange(padj, log2FoldChange) |>
    select(gene, log2FoldChange, pvalue, padj)

  # Excel tabs
  tab_up <- safe_tab(paste0(comp, "_UP"))
  tab_down <- safe_tab(paste0(comp, "_DOWN"))

  openxlsx::addWorksheet(wb, tab_up)
  openxlsx::writeData(wb, tab_up, up, withFilter = TRUE)

  openxlsx::addWorksheet(wb, tab_down)
  openxlsx::writeData(wb, tab_down, down, withFilter = TRUE)

  # Labels: top N by smallest padj within each side
  lab <- bind_rows(
    dat |> filter(Significance=="Upregulated") |> arrange(padj) |> slice_head(n = label_top_n),
    dat |> filter(Significance=="Downregulated") |> arrange(padj) |> slice_head(n = label_top_n)
  )

  up_count <- nrow(up)
  down_count <- nrow(down)

  p <- ggplot(dat, aes(x = log2FoldChange, y = negLog10Padj, color = Significance)) +
    geom_point(alpha = 0.85, size = 1.6) +
    scale_color_manual(
      values = c("Downregulated"="blue", "Not Significant"="grey70", "Upregulated"="red"),
      breaks = c("Downregulated", "Not Significant", "Upregulated"),
      name = "Significance",
      guide = guide_legend(override.aes = list(size = 4))
    ) +
    geom_vline(xintercept = c(-lfc_thr, lfc_thr), linetype="dashed", color="grey30") +
    geom_hline(yintercept = -log10(padj_thr), linetype="dashed", color="grey30") +
    ggrepel::geom_text_repel(
      data = lab,
      aes(label = gene),
      size = 4,
      max.overlaps = Inf,
      box.padding = 0.35,
      point.padding = 0.2,
      min.segment.length = 0
    ) +
    labs(
      title = paste0("volcano: ", comp),
      x = expression(log[2](Fold~Change)),
      y = "negLog10Padj"
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(size = 16, hjust = 0.5),
      axis.title = element_text(size = 14),
      axis.text  = element_text(size = 14),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 14)
    ) +
    # Zoom view WITHOUT dropping data (fixes your “top got deleted” issue)
    coord_cartesian(xlim = c(-x_lim, x_lim), ylim = c(0, y_lim), clip = "off") +
    annotate("text", x =  2,   y = y_lim, label = paste0("Up:\n", up_count),
             color = "red", size = 6, vjust = 1) +
    annotate("text", x = -2.5, y = y_lim, label = paste0("Down:\n", down_count),
             color = "blue", size = 6, vjust = 1)

  safe_comp <- safe_filename(comp)
  png_path <- file.path(out_dir, paste0("volcano_", safe_comp, ".png"))
  pdf_path <- file.path(out_dir, paste0("volcano_", safe_comp, ".pdf"))

  ggsave(png_path, p, width = 7, height = 9, dpi = 300)
  ggsave(pdf_path, p, width = 7, height = 9)

  cat("Done: ", comp, " | Up=", up_count, " Down=", down_count, "\n", sep="")
  made <- c(made, comp)
}

# Always save workbook (even if some comps skipped)
openxlsx::saveWorkbook(wb, deg_excel_out, overwrite = TRUE)

cat("\nALL FINISHED\n")
cat("Plots + DEGs Excel saved in: ", normalizePath(out_dir), "\n", sep="")

if (length(skipped) > 0) {
  cat("\nSkipped comparisons:\n")
  cat(paste0("  - ", skipped, collapse="\n"), "\n")
}
