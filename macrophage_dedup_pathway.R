##############################################################################
# GSEA on human orthologues from a DESeq2 results table
#
# What this script does:
#   1. Reads your DESeq2 table (must have a "human_gene" ortholog column)
#   2. Builds THREE different ranked gene lists:
#        Method 1: rank by log2FoldChange only
#        Method 2: rank by  -log10(padj)   * sign(log2FoldChange)
#        Method 3: rank by  -log10(pvalue) * sign(log2FoldChange)
#      Methods 2 & 3 balance statistical significance with direction of
#      change (highly recommended over raw fold-change-only ranking).
#   3. Runs GSEA (clusterProfiler) against TWO MSigDB collections:
#        - C2: "curated gene sets"     (matches your method text)
#        - C7: "immunologic signature gene sets" (ImmuneDB / ImmuneSigDB)
#      -> so you get 3 ranking methods x 2 collections = 6 analyses total
#   4. For each method x collection combo: draws a two-sided diverging bar
#      plot of the top up- and down-regulated pathways, saves it as a PDF,
#      and saves the full GSEA results table as a .txt file
#
# Packages needed (install once, then just library() them):
#   install.packages("ggplot2")
#   install.packages("dplyr")
#   install.packages("readr")
#   if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#   BiocManager::install(c("clusterProfiler", "msigdbr"))
##############################################################################


## ===========================================================================
## 1. USER SETTINGS  -- this is the only section you should need to edit
## ===========================================================================

# ---- Input / output -------------------------------------------------------
INPUT_FILE   <- "macrophage_DESEQ2_dedup.txt"   # path to your DESeq2 table (tab-separated)
OUTPUT_DIR   <- "gsea_output_dedup_100_gene"          # folder where results will be written
# (created automatically if it doesn't exist)

# ---- Column names in your input file (edit if yours differ) --------------
COL_GENE_ID     <- "gene"              # original gene ID column (not used for GSEA)
COL_HUMAN_GENE  <- "human_gene"        # human ortholog symbol column -> used for GSEA
COL_LOG2FC      <- "log2FoldChange"
COL_PVALUE      <- "pvalue"
COL_PADJ        <- "padj"

# ---- MSigDB gene set collections -------------------------------------------
# species must match the human_gene symbols (they are human, so keep "Homo sapiens")
MSIGDB_SPECIES <- "Homo sapiens"

# We now run TWO collections. Each entry needs:
#   category    - the MSigDB category code ("C2", "C7", etc.)
#   subcategory - NA to use ALL subcategories within that category,
#                 or a specific one e.g. "CP:KEGG", "IMMUNESIGDB"
#   label       - a short human-readable name used in plot titles / filenames
MSIGDB_COLLECTIONS <- list(
  list(category = "C2", subcategory = NA, label = "C2 curated gene sets"),
  list(category = "C7", subcategory = NA, label = "C7 immunologic signatures")
)

# ---- GSEA run parameters ---------------------------------------------------
GSEA_MIN_GS_SIZE   <- 100     # ignore pathways smaller than this (overlap with your ranked list)
GSEA_MAX_GS_SIZE   <- 5000    # ignore pathways larger than this
GSEA_PVALUE_CUTOFF <- 1      # keep 1 to retrieve ALL tested pathways (we filter for the plot later)
GSEA_SEED          <- 42     # random seed, keeps results reproducible

# ---- Diverging bar plot settings ------------------------------------------
TOP_N_EACH_SIDE <- 20        # how many up + how many down pathways to plot
PLOT_RANK_BY    <- "NES"     # rank pathways for the plot by Normalized Enrichment Score

PDF_WIDTH   <- 9             # inches
PDF_HEIGHT  <- 8             # inches
FONT_FAMILY <- "sans"        # try "serif" or "mono" if you prefer
FONT_SIZE   <- 12            # base font size for the plot

COLOR_UP    <- "#D7263D"     # bar color for up-regulated / positive NES pathways
COLOR_DOWN  <- "#1B998B"     # bar color for down-regulated / negative NES pathways

# Trim overly long pathway names in the plot to this many characters
MAX_LABEL_CHARS <- 55

# How many characters wide before the PLOT TITLE wraps onto a second line.
# This is what fixes titles getting cut off at the edge of the PDF.
TITLE_WRAP_CHARS <- 40


## ===========================================================================
## 2. LOAD PACKAGES
## ===========================================================================

library(clusterProfiler)
library(msigdbr)
library(ggplot2)
library(dplyr)
library(readr)

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(GSEA_SEED)


## ===========================================================================
## 3. READ + CLEAN THE INPUT DATA
## ===========================================================================

# read_tsv() also works fine for a tab-separated file even if the extension is .txt/.tsv
deseq_raw <- read_tsv(INPUT_FILE, show_col_types = FALSE)

# Keep only rows that have a real human ortholog symbol.
# In your file, unmapped genes show up as the literal string "NA" (not a true NA),
# so we catch both cases here.
deseq_clean <- deseq_raw %>%
  filter(
    !is.na(.data[[COL_HUMAN_GENE]]),
    .data[[COL_HUMAN_GENE]] != "NA",
    .data[[COL_HUMAN_GENE]] != "",
    !is.na(.data[[COL_LOG2FC]])
  )

cat("Rows in input file:      ", nrow(deseq_raw),   "\n")
cat("Rows with a human ortholog:", nrow(deseq_clean), "\n")


## ===========================================================================
## 4. HELPER FUNCTIONS
## ===========================================================================

# ---- 4a. Download a MSigDB collection and format it for clusterProfiler ----
get_term2gene <- function(category, subcategory, label) {
  if (is.na(subcategory)) {
    msigdb_sets <- msigdbr(species = MSIGDB_SPECIES, category = category)
  } else {
    msigdb_sets <- msigdbr(species = MSIGDB_SPECIES,
                           category = category,
                           subcategory = subcategory)
  }
  # clusterProfiler wants a two-column TERM2GENE data frame: pathway name, gene symbol
  t2g <- msigdb_sets %>% dplyr::select(gs_name, gene_symbol)
  cat("Loaded", label, "-", length(unique(t2g$gs_name)), "gene sets\n")
  return(t2g)
}

# ---- 4b. Build a ranked, named numeric vector for GSEA ---------------------
# GSEA needs one score per gene, sorted from highest to lowest.
# If the same human gene symbol shows up more than once (common with
# ortholog mapping), we keep only the row with the largest ABSOLUTE score,
# since that row carries the strongest evidence for that gene.
build_ranked_list <- function(df, metric_col) {
  
  df <- df %>%
    mutate(.metric = .data[[metric_col]]) %>%
    filter(!is.na(.metric), is.finite(.metric))
  
  df_dedup <- df %>%
    group_by(.data[[COL_HUMAN_GENE]]) %>%
    slice_max(order_by = abs(.metric), n = 1, with_ties = FALSE) %>%
    ungroup()
  
  ranked <- df_dedup$.metric
  names(ranked) <- df_dedup[[COL_HUMAN_GENE]]
  ranked <- sort(ranked, decreasing = TRUE)
  return(ranked)
}

# ---- 4c. Run GSEA -----------------------------------------------------------
run_gsea <- function(ranked_list, term2gene) {
  gsea_res <- GSEA(
    geneList      = ranked_list,
    TERM2GENE     = term2gene,
    minGSSize     = GSEA_MIN_GS_SIZE,
    maxGSSize     = GSEA_MAX_GS_SIZE,
    pvalueCutoff  = GSEA_PVALUE_CUTOFF,
    seed          = TRUE,
    eps           = 0,
    verbose       = FALSE
  )
  return(gsea_res)
}

# ---- 4d. Wrap long plot titles onto multiple lines --------------------------
# This is what prevents the title from being cut off at the sides of the PDF:
# instead of one long line that overflows the plot width, we insert line
# breaks so the title wraps onto 2 (or more) lines but stays fully visible.
wrap_title <- function(title, width = TITLE_WRAP_CHARS) {
  paste(strwrap(title, width = width), collapse = "\n")
}

# ---- 4e. Make + save the two-sided diverging bar plot -----------------------
make_diverging_plot <- function(gsea_res, plot_title, pdf_path) {
  
  res_df <- as.data.frame(gsea_res)
  
  if (nrow(res_df) == 0) {
    warning("No enriched pathways found for: ", plot_title, " -- skipping plot.")
    return(invisible(NULL))
  }
  
  # top N positive NES ("up") and top N negative NES ("down")
  top_up <- res_df %>%
    filter(.data[[PLOT_RANK_BY]] > 0) %>%
    arrange(desc(.data[[PLOT_RANK_BY]])) %>%
    slice_head(n = TOP_N_EACH_SIDE)
  
  top_down <- res_df %>%
    filter(.data[[PLOT_RANK_BY]] < 0) %>%
    arrange(.data[[PLOT_RANK_BY]]) %>%
    slice_head(n = TOP_N_EACH_SIDE)
  
  plot_df <- bind_rows(top_up, top_down) %>%
    mutate(
      direction = ifelse(.data[[PLOT_RANK_BY]] > 0, "Up", "Down"),
      # shorten long pathway names so labels fit on the plot
      label = ifelse(nchar(Description) > MAX_LABEL_CHARS,
                     paste0(substr(Description, 1, MAX_LABEL_CHARS), "..."),
                     Description),
      # order bars by NES for a clean diverging look
      label = factor(label, levels = label[order(.data[[PLOT_RANK_BY]])])
    )
  
  # wrap the title onto 2 lines (or more) so it isn't cut off in the PDF
  wrapped_title <- wrap_title(plot_title)
  
  p <- ggplot(plot_df, aes(x = label, y = .data[[PLOT_RANK_BY]], fill = direction)) +
    geom_col(width = 0.7, color = "grey20", linewidth = 0.2) +
    coord_flip() +
    scale_fill_manual(values = c("Up" = COLOR_UP, "Down" = COLOR_DOWN)) +
    labs(
      title = wrapped_title,
      x = NULL,
      y = paste0(PLOT_RANK_BY, " (Normalized Enrichment Score)"),
      fill = "Direction"
    ) +
    theme_minimal(base_size = FONT_SIZE, base_family = FONT_FAMILY) +
    theme(
      # lineheight spaces the two title lines out nicely;
      # margin adds breathing room below the title so bars don't crowd it
      plot.title      = element_text(face = "bold", hjust = 0.5,
                                     lineheight = 1.1,
                                     margin = margin(b = 10)),
      # extra top margin on the whole plot gives the (now taller) title room
      plot.margin     = margin(t = 15, r = 15, b = 10, l = 10),
      axis.text.y     = element_text(size = FONT_SIZE - 2),
      panel.grid.major.y = element_blank(),
      legend.position = "top"
    )
  
  ggsave(filename = pdf_path, plot = p, width = PDF_WIDTH, height = PDF_HEIGHT,
         units = "in", device = "pdf")
  
  cat("Saved plot: ", pdf_path, "\n")
  return(invisible(p))
}

# ---- 4f. Save the full results table as .txt --------------------------------
save_results_txt <- function(gsea_res, txt_path) {
  res_df <- as.data.frame(gsea_res)
  write.table(res_df, file = txt_path, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("Saved table: ", txt_path, "\n")
}


## ===========================================================================
## 5. BUILD THE THREE RANKED GENE LISTS  (these don't depend on the MSigDB
##    collection, so we build them once and reuse for both C2 and C7)
## ===========================================================================

cat("\n=== Building ranked gene lists ===\n")

# Method 1: rank by log2FoldChange only
rank1 <- build_ranked_list(deseq_clean, COL_LOG2FC)

# Method 2: rank by padj, using the "significance x direction" metric:
#
#     Metric = -log10(padj) * sign(log2FoldChange)
#
# NOTE FOR LEARNERS -- why this formula, and how to read it:
#   - "-log10(padj)" turns a small padj (very significant, e.g. 1e-17) into a
#     LARGE positive number, and a large padj (not significant, e.g. 0.9)
#     into a number near zero. So this term alone measures ONLY how
#     statistically confident we are about a gene -- it knows nothing about
#     whether the gene went up or down.
#   - "sign(log2FoldChange)" is just +1 (gene went up) or -1 (gene went down).
#     Multiplying by this puts the direction back in.
#   - Net effect: genes are ranked mostly by how statistically significant
#     they are, with direction telling GSEA which end of the list they sit
#     at. Unlike plain log2FoldChange, the actual SIZE of the fold change no
#     longer matters here -- a small-but-highly-significant change can rank
#     as extreme as a huge-but-marginally-significant one. This is the
#     "significance-driven" ranking, which is a very commonly recommended
#     approach because it balances significance and direction.
deseq_padj_weighted <- deseq_clean %>%
  mutate(
    padj_weighted_fc = -log10(.data[[COL_PADJ]]) * sign(.data[[COL_LOG2FC]])
  )
rank2 <- build_ranked_list(deseq_padj_weighted, "padj_weighted_fc")

# Method 3: rank by pvalue, using the same "significance x direction" idea:
#
#     Metric = -log10(pvalue) * sign(log2FoldChange)
#
# Identical logic to Method 2, just using the raw (unadjusted) pvalue instead
# of padj. Because pvalue is always <= padj, this ranking will generally be
# a bit "louder" / less conservative than the padj-based version in Method 2.
deseq_pval_weighted <- deseq_clean %>%
  mutate(
    pval_weighted_fc = -log10(.data[[COL_PVALUE]]) * sign(.data[[COL_LOG2FC]])
  )
rank3 <- build_ranked_list(deseq_pval_weighted, "pval_weighted_fc")

# A named list makes it easy to loop over all 3 methods below
ranking_methods <- list(
  list(id = "method1_log2FC",       label = "Ranked by log2FoldChange",                    ranked = rank1),
  list(id = "method2_padjWeighted", label = "Ranked by -log10(padj) x sign(log2FC)",       ranked = rank2),
  list(id = "method3_pvalWeighted", label = "Ranked by -log10(pvalue) x sign(log2FC)",     ranked = rank3)
)


## ===========================================================================
## 6. RUN GSEA FOR EVERY COLLECTION x EVERY RANKING METHOD
##    (2 collections x 3 methods = 6 analyses, each producing 1 PDF + 1 txt)
## ===========================================================================

for (collection in MSIGDB_COLLECTIONS) {
  
  cat("\n\n########## MSigDB collection:", collection$label, "##########\n")
  
  # download this collection's gene sets once, reuse for all 3 ranking methods
  term2gene <- get_term2gene(collection$category, collection$subcategory, collection$label)
  
  # a filesystem-friendly short tag for filenames, e.g. "C2" or "C7"
  collection_tag <- collection$category
  
  for (method in ranking_methods) {
    
    cat("\n--- ", collection$label, " | ", method$label, " ---\n", sep = "")
    
    gsea_res <- run_gsea(method$ranked, term2gene)
    
    plot_title <- paste0("GSEA (MSigDB ", collection$label, ") - ", method$label)
    
    file_tag <- paste0(collection_tag, "_", method$id)
    
    make_diverging_plot(
      gsea_res,
      plot_title = plot_title,
      pdf_path   = file.path(OUTPUT_DIR, paste0("GSEA_", file_tag, ".pdf"))
    )
    
    save_results_txt(
      gsea_res,
      file.path(OUTPUT_DIR, paste0("GSEA_", file_tag, "_results.txt"))
    )
  }
}


## ===========================================================================
## 7. DONE
## ===========================================================================

cat("\nAll done! Check the folder: ", normalizePath(OUTPUT_DIR), "\n")
cat("For each of the", length(MSIGDB_COLLECTIONS), "MSigDB collections x",
    length(ranking_methods), "ranking methods, you now have:\n")
cat("  - a PDF with the diverging bar plot (top", TOP_N_EACH_SIDE,
    "up + top", TOP_N_EACH_SIDE, "down pathways)\n")
cat("  - a .txt file with the full GSEA results table\n")