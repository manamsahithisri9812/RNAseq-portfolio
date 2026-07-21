############################################################
# REUSABLE GO ALL ENRICHMENT SCRIPT
# MULTIPLE COMPARISONS VERSION
#
# INPUT EXCEL STRUCTURE:
#   background
#   Comparison1_UP
#   Comparison1_DOWN
#   Comparison2_UP
#   Comparison2_DOWN
#   etc.
#
# REQUIRED COLUMN:
#   gene_name
#
# OUTPUT:
#   GO_ALL_results_all_comparisons.xlsx
#   Top 25 bar + dot plots for each UP and DOWN sheet
############################################################

############################
# 1) LOAD LIBRARIES
############################
suppressPackageStartupMessages({
  library(readxl)
  library(openxlsx)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(clusterProfiler)
  library(org.Mm.eg.db)
})

############################
# 2) USER SETTINGS
############################
setwd("~/Desktop/rna_seq_project/kyounghee")   # change if needed

input_file <- "All_DEG's.xlsx"      # change this
output_dir <- "GO_ALL_output"

dir.create(output_dir, showWarnings = FALSE)

background_sheet <- "background"
gene_col <- "gene_name"

top_n <- 25
go_padj_cutoff <- 0.05

orgdb <- org.Mm.eg.db

up_color <- "#c0392b"
down_color <- "#2c6fb7"

############################
# 3) HELPER FUNCTIONS
############################

clean_gene_vector <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- x[!is.na(x) & x != ""]
  unique(x)
}

ratio_to_numeric <- function(x) {
  sapply(x, function(v) {
    if (is.na(v) || !grepl("/", v, fixed = TRUE)) return(NA_real_)
    parts <- strsplit(v, "/", fixed = TRUE)[[1]]
    if (length(parts) != 2) return(NA_real_)
    numerator <- suppressWarnings(as.numeric(parts[1]))
    denominator <- suppressWarnings(as.numeric(parts[2]))
    if (is.na(numerator) || is.na(denominator) || denominator == 0) return(NA_real_)
    numerator / denominator
  })
}

convert_to_entrez <- function(genes) {
  mapped <- suppressWarnings(
    bitr(
      genes,
      fromType = "SYMBOL",
      toType = "ENTREZID",
      OrgDb = orgdb
    )
  )

  if (is.null(mapped) || nrow(mapped) == 0) {
    return(data.frame(SYMBOL = character(0), ENTREZID = character(0)))
  }

  mapped <- mapped[!duplicated(mapped$SYMBOL), , drop = FALSE]
  return(mapped)
}

run_go_all <- function(target_genes, background_genes) {

  target_map <- convert_to_entrez(target_genes)
  background_map <- convert_to_entrez(background_genes)

  target_entrez <- unique(target_map$ENTREZID)
  background_entrez <- unique(background_map$ENTREZID)

  cat("Mapped target genes:", length(target_entrez), "\n")
  cat("Mapped background genes:", length(background_entrez), "\n")

  if (length(target_entrez) < 5) {
    cat("Too few mapped target genes. Skipping.\n")
    return(data.frame())
  }

  if (length(background_entrez) < 10) {
    cat("Too few mapped background genes. Skipping.\n")
    return(data.frame())
  }

  ego <- enrichGO(
    gene          = target_entrez,
    universe      = background_entrez,
    OrgDb         = orgdb,
    keyType       = "ENTREZID",
    ont           = "ALL",
    pool          = TRUE,
    pAdjustMethod = "BH",
    pvalueCutoff  = 1,
    qvalueCutoff  = 1,
    readable      = TRUE
  )

  go_df <- as.data.frame(ego)

  if (nrow(go_df) == 0) {
    return(data.frame())
  }

  go_df <- go_df %>%
    dplyr::filter(!is.na(p.adjust)) %>%
    dplyr::filter(p.adjust <= go_padj_cutoff) %>%
    dplyr::arrange(p.adjust, dplyr::desc(Count))

  if (nrow(go_df) == 0) {
    return(data.frame())
  }

  go_df$RichFactor <- ratio_to_numeric(go_df$GeneRatio) / ratio_to_numeric(go_df$BgRatio)
  go_df$padj <- go_df$p.adjust

  go_df <- go_df %>%
    dplyr::select(
      ID,
      Description,
      GeneRatio,
      BgRatio,
      RichFactor,
      FoldEnrichment,
      zScore,
      pvalue,
      p.adjust,
      qvalue,
      geneID,
      Count,
      padj
    )

  return(go_df)
}

wrap_terms <- function(x, width = 45) {
  stringr::str_wrap(x, width = width)
}

make_barplot <- function(go_df, title_text, out_file, color_use) {

  if (is.null(go_df) || nrow(go_df) == 0) {
    cat("No GO terms to plot for:", title_text, "\n")
    return(NULL)
  }

  plot_df <- go_df %>%
    dplyr::slice_head(n = top_n) %>%
    dplyr::mutate(
      neglog10_padj = -log10(p.adjust),
      Description_wrapped = wrap_terms(Description, 45)
    ) %>%
    dplyr::arrange(neglog10_padj) %>%
    dplyr::mutate(
      Description_wrapped = factor(Description_wrapped, levels = Description_wrapped)
    )

  xmax <- max(plot_df$neglog10_padj, na.rm = TRUE)
  if (!is.finite(xmax)) xmax <- 5

  p <- ggplot(plot_df, aes(x = neglog10_padj, y = Description_wrapped)) +
    geom_col(fill = color_use) +
    geom_text(aes(label = Count), hjust = -0.2, size = 3.5) +
    labs(
      title = title_text,
      x = "-log10(adjusted p-value)",
      y = NULL
    ) +
    theme_bw(base_size = 14) +
    theme(
      plot.title = element_text(hjust = 0.5),
      axis.text.y = element_text(size = 9),
      axis.text.x = element_text(size = 11),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    ) +
    xlim(0, xmax + 5)

  ggsave(out_file, p, width = 12, height = 9, dpi = 300, bg = "white")
  print(p)
  return(p)
}

make_dotplot <- function(go_df, title_text, out_file, color_use) {

  if (is.null(go_df) || nrow(go_df) == 0) {
    cat("No GO terms to plot for:", title_text, "\n")
    return(NULL)
  }

  plot_df <- go_df %>%
    dplyr::slice_head(n = top_n) %>%
    dplyr::mutate(
      Description_wrapped = wrap_terms(Description, 45)
    ) %>%
    dplyr::arrange(FoldEnrichment) %>%
    dplyr::mutate(
      Description_wrapped = factor(Description_wrapped, levels = Description_wrapped)
    )

  p <- ggplot(plot_df, aes(x = FoldEnrichment, y = Description_wrapped)) +
    geom_point(aes(size = Count), color = color_use) +
    labs(
      title = title_text,
      x = "Fold Enrichment",
      y = NULL,
      size = "Count"
    ) +
    theme_bw(base_size = 14) +
    theme(
      plot.title = element_text(hjust = 0.5),
      axis.text.y = element_text(size = 9),
      axis.text.x = element_text(size = 11),
      panel.grid.minor = element_blank()
    )

  ggsave(out_file, p, width = 9, height = 11, dpi = 300, bg = "white")
  print(p)
  return(p)
}

safe_sheet_name <- function(x) {
  x <- gsub("[\\[\\]\\*\\?/\\\\:]", "_", x)
  substr(x, 1, 31)
}

safe_file_name <- function(x) {
  gsub("[^A-Za-z0-9_]+", "_", x)
}

############################
# 4) READ INPUT + BACKGROUND
############################
sheet_names <- excel_sheets(input_file)

cat("Sheets found:\n")
print(sheet_names)

if (!(background_sheet %in% sheet_names)) {
  stop(paste("Background sheet not found:", background_sheet))
}

background_df <- read_excel(input_file, sheet = background_sheet)
background_df <- as.data.frame(background_df)
colnames(background_df) <- trimws(colnames(background_df))

if (!(gene_col %in% colnames(background_df))) {
  stop(paste("Gene column not found in background sheet:", gene_col))
}

background_genes <- clean_gene_vector(background_df[[gene_col]])

cat("Background genes:", length(background_genes), "\n")

############################
# 5) AUTO-DETECT COMPARISONS
############################
up_sheets <- sheet_names[grepl("_up$", sheet_names, ignore.case = TRUE)]
down_sheets <- sheet_names[grepl("_down$", sheet_names, ignore.case = TRUE)]

up_base <- sub("_up$", "", up_sheets, ignore.case = TRUE)
down_base <- sub("_down$", "", down_sheets, ignore.case = TRUE)

comparison_names <- intersect(up_base, down_base)

if (length(comparison_names) == 0) {
  stop("No paired comparison sheets found. Expected names like Comparison_UP and Comparison_DOWN.")
}

cat("Comparisons detected:\n")
print(comparison_names)

############################
# 6) RUN GO ALL FOR ALL COMPARISONS
############################
output_excel <- file.path(output_dir, "GO_ALL_results_all_comparisons.xlsx")
wb <- createWorkbook()

for (comp in comparison_names) {

  cat("\n============================\n")
  cat("Running comparison:", comp, "\n")
  cat("============================\n")

  matching_up_sheet <- up_sheets[tolower(up_base) == tolower(comp)][1]
  matching_down_sheet <- down_sheets[tolower(down_base) == tolower(comp)][1]

  cat("UP sheet:", matching_up_sheet, "\n")
  cat("DOWN sheet:", matching_down_sheet, "\n")

  up_df <- read_excel(input_file, sheet = matching_up_sheet)
  down_df <- read_excel(input_file, sheet = matching_down_sheet)

  up_df <- as.data.frame(up_df)
  down_df <- as.data.frame(down_df)

  colnames(up_df) <- trimws(colnames(up_df))
  colnames(down_df) <- trimws(colnames(down_df))

  if (!(gene_col %in% colnames(up_df))) {
    stop(paste("Gene column not found in sheet:", matching_up_sheet))
  }

  if (!(gene_col %in% colnames(down_df))) {
    stop(paste("Gene column not found in sheet:", matching_down_sheet))
  }

  up_genes <- clean_gene_vector(up_df[[gene_col]])
  down_genes <- clean_gene_vector(down_df[[gene_col]])

  cat("Up genes:", length(up_genes), "\n")
  cat("Down genes:", length(down_genes), "\n")

  cat("\nRunning GO ALL for UP genes...\n")
  go_up <- run_go_all(up_genes, background_genes)

  cat("\nRunning GO ALL for DOWN genes...\n")
  go_down <- run_go_all(down_genes, background_genes)

  up_result_sheet <- safe_sheet_name(paste0(comp, "_GO_ALL_UP"))
  down_result_sheet <- safe_sheet_name(paste0(comp, "_GO_ALL_DOWN"))

  addWorksheet(wb, up_result_sheet)
  writeData(wb, up_result_sheet, go_up)

  addWorksheet(wb, down_result_sheet)
  writeData(wb, down_result_sheet, go_down)

  comp_safe <- safe_file_name(comp)

  make_barplot(
    go_df = go_up,
    title_text = paste0(comp, " UP - GO ALL"),
    out_file = file.path(output_dir, paste0(comp_safe, "_UP_GO_ALL_barplot_top25.png")),
    color_use = up_color
  )

  make_dotplot(
    go_df = go_up,
    title_text = paste0(comp, " UP - GO ALL"),
    out_file = file.path(output_dir, paste0(comp_safe, "_UP_GO_ALL_dotplot_top25.png")),
    color_use = up_color
  )

  make_barplot(
    go_df = go_down,
    title_text = paste0(comp, " DOWN - GO ALL"),
    out_file = file.path(output_dir, paste0(comp_safe, "_DOWN_GO_ALL_barplot_top25.png")),
    color_use = down_color
  )

  make_dotplot(
    go_df = go_down,
    title_text = paste0(comp, " DOWN - GO ALL"),
    out_file = file.path(output_dir, paste0(comp_safe, "_DOWN_GO_ALL_dotplot_top25.png")),
    color_use = down_color
  )
}

saveWorkbook(wb, output_excel, overwrite = TRUE)

cat("\nSaved Excel:", output_excel, "\n")
cat("\nAll GO ALL enrichment analyses and plots completed successfully.\n")