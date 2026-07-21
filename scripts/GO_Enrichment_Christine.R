
library(clusterProfiler)
library(org.Mm.eg.db)
library(readxl)
library(openxlsx)
library(dplyr)

# Load the input Excel file
input_file <- "ClusterProfiler_GO_Inputs_Christine.xlsx"
sheets <- excel_sheets(input_file)

# Get the background gene list
background <- read_excel(input_file, sheet = "background")$gene_name

# Filter to just *_up and *_down sheets
comparison_sheets <- sheets[grepl("(_up|_down)$", sheets)]

# Extract base comparison names
comparisons <- unique(gsub("(_up|_down)$", "", comparison_sheets))

# Create workbook to store all results
wb <- createWorkbook()

# Run enrichment for each comparison
for (comp in comparisons) {
  message("Running GO enrichment for: ", comp)

  # Define expected sheet names
  up_sheet <- paste0(comp, "_up")
  down_sheet <- paste0(comp, "_down")

  # Read upregulated genes if sheet exists
  up_genes <- if (any(tolower(up_sheet) %in% tolower(sheets))) {
    read_excel(input_file, sheet = up_sheet)$gene_name
  } else {
    NULL
  }

  # Read downregulated genes if sheet exists
  down_genes <- if (any(tolower(down_sheet) %in% tolower(sheets))) {
    read_excel(input_file, sheet = down_sheet)$gene_name
  } else {
    NULL
  }

  # Run GO enrichment
  if (!is.null(up_genes) && length(up_genes) > 0) {
    go_up <- enrichGO(gene = up_genes,
                      universe = background,
                      OrgDb = org.Mm.eg.db,
                      keyType = "SYMBOL",
                      ont = "BP",
                      pAdjustMethod = "BH",
                      qvalueCutoff = 0.05,
                      readable = TRUE)
    sheet_name <- substr(paste0(comp, "_up"), 1, 31)
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet = sheet_name, as.data.frame(go_up))
  }

  if (!is.null(down_genes) && length(down_genes) > 0) {
    go_down <- enrichGO(gene = down_genes,
                        universe = background,
                        OrgDb = org.Mm.eg.db,
                        keyType = "SYMBOL",
                        ont = "BP",
                        pAdjustMethod = "BH",
                        qvalueCutoff = 0.05,
                        readable = TRUE)
    sheet_name <- substr(paste0(comp, "_down"), 1, 31)
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet = sheet_name, as.data.frame(go_down))
  }
}

# Save final workbook
saveWorkbook(wb, "GO_enrichment_results_Christine.xlsx", overwrite = TRUE)
