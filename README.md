 MM/CM TME analysis
Sharma, Priyanka
30 July, 2026

 Table of Contents
1 Per-Sample Processing, Doublet Removal & Merge (Singlets) ............................................................. 5
1.1 Doublet rate control ................................................................................................................................. 5
1.2 Per-sample processing (process_sample function) .............................................................................. 5
1.3 DoubletFinder ........................................................................................................................................... 5
1.4 Combine samples .................................................................................................................................... 6
1.5 Merged analysis (singlets only) .............................................................................................................. 6
1.6 Marker & gene-score analysis (singlets) ................................................................................................ 6
2 Immune-Only Cluster Welch t-tests (CM vs MM), Normalized to Tumor Denominator ...................... 8
2.1 Denominator update ................................................................................................................................ 8
2.2 What this script does ............................................................................................................................... 8
2.3 Pipeline sections ...................................................................................................................................... 8
3 Macrophage/DC Subsetting & Re-clustering........................................................................................ 10
3.1 Load merged object ............................................................................................................................... 10
3.2 Annotate remaining clusters ................................................................................................................. 10
3.3 Subset to macrophage/DC clusters (non-melanoma)......................................................................... 10
3.4 Preprocessing and UMAP on the subset.............................................................................................. 10
3.5 UMAP plots............................................................................................................................................. 10
3.6 Condition grouping................................................................................................................................. 11
3.7 Differential expression........................................................................................................................... 11
3.8 Save output............................................................................................................................................. 11
4 Macrophage Pseudobulk DESeq2 Analysis — Zebrafish CM vs MM ................................................. 12
4.1 Key settings ............................................................................................................................................ 12
4.2 Pipeline steps ......................................................................................................................................... 12
4.3 Shared heatmap infrastructure ............................................................................................................. 13
4.4 Volcano plots.......................................................................................................................................... 13
5 GSEA on Human Orthologues from the DESeq2 Results Table .......................................................... 14
5.1 What this script does ............................................................................................................................. 14
5.2 Required packages................................................................................................................................. 14
5.3 User settings section ............................................................................................................................. 14
Sharma, Priyanka – MM/CM TME analysis
2

 5.4 Data loading ........................................................................................................................................... 15 5.5 Helper functions ..................................................................................................................................... 15 5.6 Ranking-method notes (Method 2 explained) ...................................................................................... 15 5.7 Run and finish......................................................................................................................................... 15
Sharma, Priyanka – MM/CM TME analysis
3

 scRNA-seq Zebrafish CM vs MM Macrophage Analysis Pipeline
Notes compiled from analysis script comments, in pipeline order
Sharma, Priyanka – MM/CM TME analysis
–4

 1 Per-SampleProcessing,DoubletRemoval&Merge (Singlets)
Script: processing_cm_MM13_df_g2.R
Sets up per-sample and merged output folders and defines the core pipeline parameters (PCA dims
used, pN, clustering resolution).
1.1 Doubletratecontrol
Estimate a 10x-like doublet rate from the recovered cell count for each sample.
Cap that estimate to a low rate to reduce the number of called doublets (a conservative choice). Piecewise (step) doublet-rate rule, no interpolation:
< 1000 cells → 0.4% 1000–4999 cells → 0.8% 5000–9999 cells → 3.9% ≥ 10000 cells → 7.0%
1.2 Per-sampleprocessing(process_samplefunction)
Read the CellBender-corrected matrix and create the Seurat object. Calculate percent.mt1 (mitochondrial content).
Filter cells (nFeature/percent.mt2 thresholds).
Normalize data and find variable features.
Build neighbors, clusters, and UMAP — needed as input for DoubletFinder.
1.3 DoubletFinder
Choose pK by the standard method: the pK that maximizes the BCmetric.
Always keep at least 1 expected doublet — otherwise DoubletFinder fails or becomes meaningless.
Grab the newest DoubletFinder output columns and standardize their names.
Drop the many temporary DoubletFinder columns afterward to avoid confusion once samples are merged.
Save a per-sample doublet summary.
1. http://percent.mt 2. http://percent.mt
Sharma, Priyanka – MM/CM TME analysis
 Per-Sample Processing, Doublet Removal & Merge (Singlets) – 5

 1.4 Combinesamples
Process all *.h5 files found in the working directory.
Subset every sample to singlets before merging (recommended practice).
Report singlet retention fraction per sample.
Merge singlets only.
Use orig.ident for sample identity — more reliable than parsing it back out of cell names.
1.5 Mergedanalysis(singletsonly)
Standard downstream workflow on the merged singlet object: normalize, variable features, scale, PCA, UMAP/t-SNE, neighbors, clusters.
Generate merged-level UMAP plots (by sample, by cluster).
Confirm DF_class exists in the merged object and only contains "Singlet".
1.6 Marker&gene-scoreanalysis(singlets)
Run FindAllMarkers for per-cluster marker genes.
Compute a combined BRAF vs CCND1 expression score/category and plot it on the UMAP.
Sharma, Priyanka – MM/CM TME analysis
Per-Sample Processing, Doublet Removal & Merge (Singlets) – 6

 Sharma, Priyanka – MM/CM TME analysis
  Per-Sample Processing, Doublet Removal & Merge (Singlets) – 7

 2 Immune-OnlyClusterWelcht-tests(CMvsMM), Normalized to Tumor Denominator
Script: tttest_norm_to_tumor.R
2.1 Denominatorupdate
Numerator = immune cluster cell count.
Denominator = tumor-cell counts, taken from group-specific cluster lists (not a single shared list).
CM denominator clusters: 1, 3, 11, 13, 20, 21. MM denominator clusters: 0, 4, 5, 6, 7, 8, 9, 12.
2.2 Whatthisscriptdoes
Restricts the analysis to 6 samples only: CM1, CM2, CM3, MM1, MM2, MM3. Renames old sample IDs automatically to the CM/MM scheme.
Uses immune clusters for the numerator only.
Uses group-specific tumor clusters as the denominator.
Runs per-cluster Welch t-tests.
Runs combined-cluster Welch t-tests for Macrophage_2 + Macrophage_17 + DCs_19 pooled together.
2.3 Pipelinesections
User settings (sample renaming map, color palettes, cluster-to-cell-type labels, denominator cluster lists, clusters to combine).
Helper functions (sample ordering, color assignment, cluster→cell-type lookup, safe Welch t-test wrapper).
Load data, rename samples, and keep only the 6 samples of interest. Build the full metadata table.
Define denominator cells from the group-specific tumor clusters. Define immune numerator cells.
Build per-cluster long-format data — Proportion = immune cluster cells ÷ group-specific tumor denominator cells.
Run per-cluster t-tests.
Generate the per-cluster boxplot PDF.
Generate a second boxplot PDF with clusters ordered by p-value.
Immune-Only Cluster Welch t-tests (CM vs MM), Normalized to Tumor Denominator – 8
Sharma, Priyanka – MM/CM TME analysis

 Combined analysis: Macrophage_2 + Macrophage_17 + DCs_19 pooled, denominator still the group-specific tumor clusters.
Generate the combined boxplot PDF.
Sharma, Priyanka – MM/CM TME analysis
 Immune-Only Cluster Welch t-tests (CM vs MM), Normalized to Tumor Denominator – 9

 3 Macrophage/DCSubsetting&Re-clustering
Script: macrophage_reclustering_newF2.R
3.1
3.2
3.3
3.4
3.5
Loadmergedobject
Load the original merged (checkpoint, singlets-only) Seurat object.
Annotateremainingclusters
Define readable labels for the clusters of interest (Macrophage_2, Macrophage_17, DCs_18/19), with all other clusters labeled generically as "<cluster>_non_macrophage".
Save the annotated cluster assignment table for verification.
Subsettomacrophage/DCclusters(non-melanoma)
Subset the merged object down to just the macrophage/DC clusters of interest.
Add the readable labels to the object first, then subset — so labels carry over cleanly.
PreprocessingandUMAPonthesubset
Create a dedicated output directory for this subset analysis.
Re-run the standard workflow on the subset: normalize, variable features, scale, PCA, neighbors, clusters, UMAP.
Save cell counts per new cluster.
UMAPplots
UMAP colored by sample.
UMAP colored by (new) cluster, labeled.
UMAP colored by the original/readable cell-type labels carried over from the full merged object.
Sharma, Priyanka – MM/CM TME analysis
Macrophage/DC Subsetting & Re-clustering – 10

 3.6 Conditiongrouping
Merge biological replicates into two conditions: Control (CM1–CM3) vs Treated (MM1–MM3). UMAP colored by condition.
3.7 Differentialexpression
Section placeholder present in the script for differential gene expression — not yet filled in.
3.8 Saveoutput
Save the final macrophage/DC Seurat subset object to the output directory.
Sharma, Priyanka – MM/CM TME analysis
 Macrophage/DC Subsetting & Re-clustering – 11

 4 MacrophagePseudobulkDESeq2Analysis—Zebrafish CMvsMM
Script: macrophage_pseudobulk_new_heatmap.R
Includes M1/M2 marker analysis, human ortholog mapping, heatmaps, and volcano plots.
4.1 Keysettings
All significance calls and plot y-axes use raw p-value (not padj).
All plot labels use a dual "zebrafish (HUMAN)" format, falling back to the zebrafish name alone when no human ortholog exists.
Volcano 1: labels the top 10 lowest-p-value genes plus the top 10 highest-LFC-up and top 10 lowest-LFC-down genes.
Volcano 3: M1/M2 marker genes highlighted, with a full explicit legend.
Heatmaps 2 & 4: rows organized as M1 block (top) | M1+M2 block (middle) | M2 block (bottom), with hierarchical clustering performed separately within each block.
New in this version: every heatmap (1, 2, 3, 4) also gets a horizontal twin — samples as rows, genes as columns, gene labels slanted 45°. Heatmaps 1 & 3 (top-N DE gene heatmaps) are generated for every value in top_n_list (default 30 and 60), each as vertical + horizontal versions.
4.2 Pipelinesteps
Step 1 — Read the Seurat object in (macrophage/DC subset from Day 3). Step 2 — Aggregate to a pseudobulk count matrix (genes × samples).
Sharma, Priyanka – MM/CM TME analysis
 Macrophage Pseudobulk DESeq2 Analysis — Zebrafish CM vs MM – 12

 Step 3 — Build sample metadata (assign CM/MM condition from sample name pattern). Step 4 — Run DESeq2 (MM vs CM contrast).
Step 5 — VST transform for visualization.
Step 6 — PCA plot of samples.
Step 7 — Define the M1 and M2 marker gene lists.
Step 8 — Load human ortholog mapping and join it onto the DESeq2 results table; build the dual "zebrafish (HUMAN)" display-label helper (falls back to the zebrafish name only when no ortholog is found); refresh the up/down gene tables and marker table with the human_gene column.
Step 9 — Identify which M1/M2 markers fall among the up- and down-regulated genes.
4.3 Sharedheatmapinfrastructure
Helper to rename the rows of a z-scored matrix to dual "zf (HUMAN)" labels, preserving row order.
New generic horizontal-heatmap writer: takes a vertical z-scored matrix (genes as rows, already dual-labeled; samples as columns), transposes it, and saves a pheatmap PDF with gene labels slanted 45° via angle_col.
Auto-width helper for horizontal heatmaps — width grows with the number of genes so slanted labels don't overlap.
4.4 Volcanoplots
All volcano labels use the dual "zebrafish (HUMAN)" format when an ortholog exists, plain zebrafish name otherwise.
build_vdf constructs the plotting data frame; the label_gene column is set to the dual label only for genes selected to be labeled.
Volcano 1 (standard): top 10 lowest p-value + top 10 up-LFC + top 10 down-LFC genes labeled.
Volcano 2 (human orthologs): top 10 up/down genes that have a human ortholog, labeled by the human gene name.
Volcano 3 (M1/M2 markers): M1/M2 markers highlighted with dual labels and a full explicit legend covering all six possible marker/direction categories — only categories actually present in the data are shown.
Sharma, Priyanka – MM/CM TME analysis
Macrophage Pseudobulk DESeq2 Analysis — Zebrafish CM vs MM – 13

 5 GSEAonHumanOrthologuesfromtheDESeq2Results Table
Script: macrophage_dedup_pathway.R
5.1 Whatthisscriptdoes
Reads the DESeq2 results table (must contain a "human_gene" ortholog column). Builds three different ranked gene lists:
Method 1 — rank by log2FoldChange only.
Method 2 — rank by −log10(padj) × sign(log2FoldChange). Method 3 — rank by −log10(pvalue) × sign(log2FoldChange).
Methods 2 & 3 balance statistical significance with direction of change, and are recommended over raw fold-change-only ranking.
Runs GSEA (clusterProfiler) against two MSigDB collections: C2 (curated gene sets) and C7 (immunologic signature gene sets / ImmuneDB / ImmuneSigDB) — 3 ranking methods × 2 collections = 6 analyses total.
For each method × collection combination: draws a two-sided diverging bar plot of the top up- and down-regulated pathways (saved as PDF) and saves the full GSEA results table (saved
as .txt).
5.2 Requiredpackages
ggplot2, dplyr, readr
BiocManager, then clusterProfiler and msigdbr via BiocManager::install()
5.3 Usersettingssection
Input/output paths (output folder created automatically if missing). Column names in the input file (edit if they differ from defaults).
MSigDB gene set collections — species must match the human_gene symbols (kept as "Homo sapiens"); each of the two collection entries needs a category code (e.g. "C2", "C7"), a subcategory (NA = all subcategories, or a specific one like "CP:KEGG" / "IMMUNESIGDB"), and a short human-readable label for titles/filenames.
GSEA run parameters.
Diverging bar plot settings — long pathway names are trimmed to a set character length; plot titles wrap onto a second line once they exceed a set width, which fixes titles getting cut off at the PDF edge.
Sharma, Priyanka – MM/CM TME analysis
GSEA on Human Orthologues from the DESeq2 Results Table – 14

 5.4 Dataloading
read_tsv() works fine for a tab-separated file even when the file extension is .txt or .tsv.
Keeps only rows with a real human ortholog symbol — unmapped genes appear in the file as the literal string "NA" (not a true NA), so both cases are caught.
5.5 Helperfunctions
Download a MSigDB collection and format it into the two-column TERM2GENE data frame (pathway name, gene symbol) that clusterProfiler expects.
Build a ranked, named numeric vector for GSEA. If the same human gene symbol appears more than once (common after ortholog mapping), keep only the row with the largest absolute score, since that carries the strongest evidence.
Run GSEA.
Wrap long plot titles onto multiple lines so nothing gets cut off at the sides of the PDF.
Build and save the two-sided diverging bar plot: shows the top-N positive-NES ("up") and top-N negative-NES ("down") pathways, shortens long pathway names for the labels, orders bars by NES for a clean diverging look, wraps the title, and adds extra spacing/margin so the (now taller) wrapped title doesn't crowd the bars.
Save the full GSEA results table as .txt.
5.6 Ranking-methodnotes(Method2explained)
−log10(padj) turns a very small padj (highly significant) into a large positive number, and a large padj (not significant) into a number near zero — so this term alone measures statistical confidence only, with no information about direction.
Multiplying by sign(log2FoldChange) puts the up/down direction back in.
Net effect: genes are ranked mostly by how statistically significant they are, with direction determining which end of the list they land on. Unlike plain log2FoldChange, the size of the fold change no longer matters — a small-but-highly-significant change can rank as extreme as a large-but-marginally-significant one. This "significance-driven" ranking is a commonly recommended approach because it balances significance and direction.
Method 3 uses the identical logic but with the raw (unadjusted) p-value instead of padj — because p-value is always ≤ padj, this ranking is generally a bit "louder"/less conservative than the padj-based version.
5.7 Runandfinish
Run GSEA for every collection × every ranking method (2 × 3 = 6 analyses, each producing one PDF and one .txt file); each collection is downloaded once and reused across all 3 ranking methods.
Sharma, Priyanka – MM/CM TME analysis
GSEA on Human Orthologues from the DESeq2 Results Table – 15

 A filesystem-friendly short tag (e.g. "C2", "C7") is used for output filenames.
Sharma, Priyanka – MM/CM TME analysis
 GSEA on Human Orthologues from the DESeq2 Results Table – 16
