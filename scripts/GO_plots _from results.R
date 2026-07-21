# =========================
# PLOT ONLY from existing GO result Excel files (BP/CC/MF)
# FIXED for long pathway names:
# - wraps Description text
# - increases left margin
# - larger output size
# Also:
# - Top N terms chosen by smallest p.adjust
# - Dot color red (more significant) -> blue (less significant) via -log10(p.adjust)
# - Bar: UP red, DOWN blue
# =========================

suppressPackageStartupMessages({
library(readxl)
library(dplyr)
library(stringr)
library(ggplot2)
})

# ---- INPUT GO RESULTS EXCELS (already created) ----
bp_file <- "GO_results_BP.xlsx"
cc_file <- "GO_results_CC.xlsx"
mf_file <- "GO_results_MF.xlsx"

# ---- SETTINGS ----
top_terms_plot <- 20
wrap_width <- 45 # << adjust if needed (smaller = more wrapping)
plot_width <- 12 # wider plots help long labels
plot_height <- 8
left_margin_pt <- 40 # more space for long labels (increase if still squished)

# ---- Core plotting function ----
plot_go_from_table <- function(go_tbl, title, direction=c("up","down"),
out_bar_png, out_dot_png,
top_n=20, wrap_width=45,
plot_width=12, plot_height=8,
left_margin_pt=40){

direction <- match.arg(direction)
col_bar <- if(direction == "up") "#9b1c1c" else "#1f5aa6"

# clean + TOP by padj + wrap long pathway names
d <- go_tbl %>%
filter(!is.na(p.adjust)) %>%
mutate(
FoldEnrichment = as.numeric(FoldEnrichment),
Count = as.numeric(Count),
sig = -log10(pmax(p.adjust, 1e-300)),
Description = str_wrap(as.character(Description), width = wrap_width)
) %>%
arrange(p.adjust, desc(FoldEnrichment)) %>% # << TOP by padj
slice_head(n = top_n) %>%
mutate(Description = factor(Description, levels = rev(Description)))

if(nrow(d) == 0) return(invisible(NULL))

# BARPLOT
p_bar <- ggplot(d, aes(x = FoldEnrichment, y = Description)) +
geom_col(fill = col_bar) +
geom_text(aes(label = Count), hjust = -0.2, size = 3) +
labs(title = title, x = "Fold Enrichment", y = NULL) +
theme_classic(base_size = 12) +
theme(
plot.title = element_text(hjust = 0.5),
plot.margin = margin(10, 20, 10, left_margin_pt)
) +
coord_cartesian(xlim = c(0, max(d$FoldEnrichment, na.rm=TRUE) * 1.12))

ggsave(out_bar_png, p_bar, width = plot_width, height = plot_height, dpi = 300)

# DOTPLOT (red->blue)
p_dot <- ggplot(d, aes(x = FoldEnrichment, y = Description)) +
geom_point(aes(size = Count, color = sig), alpha = 0.95) +
scale_color_gradient(low = "blue", high = "red") +
labs(title = title, x = "Fold Enrichment", y = NULL, color = "-log10(p.adjust)") +
theme_classic(base_size = 12) +
theme(
plot.title = element_text(hjust = 0.5),
plot.margin = margin(10, 20, 10, left_margin_pt)
)

ggsave(out_dot_png, p_dot, width = plot_width, height = plot_height, dpi = 300)

invisible(list(bar = p_bar, dot = p_dot))
}

# ---- Process one ontology Excel ----
process_one_ontology_file <- function(xlsx_path, ontology_label){
if(!file.exists(xlsx_path)) stop("File not found: ", xlsx_path)

out_dir <- file.path(getwd(), paste0("GO_plots_from_results_", ontology_label))
dir.create(out_dir, showWarnings = FALSE)

sheets <- readxl::excel_sheets(xlsx_path)

# Select sheets ending in _GO_<ONT>
go_sheets <- sheets[grepl(paste0("_GO_", ontology_label, "$"), sheets, ignore.case = TRUE)]

if(length(go_sheets) == 0){
message("No GO sheets found in ", xlsx_path, " for ", ontology_label)
return(invisible(NULL))
}

for(sh in go_sheets){
go_tbl <- readxl::read_xlsx(xlsx_path, sheet = sh) %>% as.data.frame()
if(nrow(go_tbl) == 0) next

required <- c("Description","FoldEnrichment","Count","p.adjust")
if(!all(required %in% colnames(go_tbl))){
message("Skipping sheet (missing required columns): ", sh)
next
}

# Direction from sheet name
direction <- ifelse(grepl("_up_", sh, ignore.case = TRUE), "up",
ifelse(grepl("_down_", sh, ignore.case = TRUE), "down", "up"))

# Title without ontology suffix
base_title <- sub(paste0("_GO_", ontology_label, "$"), "", sh, ignore.case = TRUE)
title <- paste0(base_title, " — ", ontology_label)

# Safe filename
safe_name <- gsub("[^A-Za-z0-9_\\-]", "_", sh)

out_bar <- file.path(out_dir, paste0(safe_name, "_barplot.png"))
out_dot <- file.path(out_dir, paste0(safe_name, "_dotplot.png"))

plot_go_from_table(
go_tbl,
title = title,
direction = direction,
out_bar_png = out_bar,
out_dot_png = out_dot,
top_n = top_terms_plot,
wrap_width = wrap_width,
plot_width = plot_width,
plot_height = plot_height,
left_margin_pt = left_margin_pt
)
}

message("DONE ✅ Plots saved in: ", normalizePath(out_dir))
}

# ---- RUN FOR BP / CC / MF ----
process_one_ontology_file(bp_file, "BP")
process_one_ontology_file(cc_file, "CC")
process_one_ontology_file(mf_file, "MF")