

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

