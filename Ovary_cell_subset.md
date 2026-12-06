Isolating Germline, Escort, Follicle, and Polar Cells from *Drosophila*
Ovary Single-Cell RNA-seq Data
================
Levon Galstyan
December 6, 2026

# Overview

This analysis selects germline, escort, follicle and polar cells from a single-cell
RNA-seq atlas of the adult *Drosophila* ovary, for later gene regulatory
network analysis. The three samples are filtered for quality, cleared of
doublets, normalized with SCTransform and integrated. The cells are then
clustered, and the clusters holding the pre-follicle, follicle and polar
cells are identified with marker genes and saved. Escort cells and germ
cells are saved as separate subsets as well.

## Data source

The single-cell RNA-seq data analysed here come from:

Rust, K., Byrnes, L.E., Yu, K.S. *et al.* A single-cell atlas and
lineage analysis of the adult *Drosophila* ovary. *Nat Commun* **11**,
5628 (2020). <https://doi.org/10.1038/s41467-020-19361-0>

# Libraries

``` r
library(Seurat)
library(scuttle)      # isOutlier() for MAD filtering
library(scDblFinder)  # doublet detection
library(glmGamPoi)    # speeds up SCTransform (used automatically)
```

# Load data

Three adult ovary datasets were downloaded from the Gene Expression
Omnibus (GEO), series
[GSE136162](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136162),
as processed 10x Genomics count matrices:

| Sample folder | GEO accession | GEO title | Genotype |
|----|----|----|----|
| `sample_1/` | GSM4615209 | Adult ovary dataset1 | *109-30-Gal4/+; 13CO6-GFP/UAS-CD8::GFP* (MACS-enriched) |
| `sample_2/` | GSM4615210 | Adult ovary dataset2 | Canton-S |
| `sample_3/` | GSM4615211 | Adult ovary dataset3 | Canton-S |

All three were generated with the 10x Genomics Chromium Single Cell 3’
v2 kit and sequenced on a HiSeq 2500.

Each sample folder contains the three compressed files that `Read10X()`
expects:

    sample_1/
    ├── barcodes.tsv.gz
    ├── features.tsv.gz
    └── matrix.mtx.gz

``` r
data1 <- Read10X("sample_1/")
data2 <- Read10X("sample_2/")
data3 <- Read10X("sample_3/")

seurat.1 <- CreateSeuratObject(counts = data1, project = "sample_1")
seurat.2 <- CreateSeuratObject(counts = data2, project = "sample_2")
seurat.3 <- CreateSeuratObject(counts = data3, project = "sample_3")
```

## Merge samples

Cell IDs get a sample prefix because some barcodes appear in more than
one sample.

``` r
merged_seu <- merge(
  seurat.1,
  y = c(seurat.2, seurat.3),
  add.cell.ids = c("sample1", "sample2", "sample3")
)

unique(merged_seu@meta.data$orig.ident)
```

    ## [1] "sample_1" "sample_2" "sample_3"

# Quality control

## Mitochondrial percentage

The pattern `^mt:` matches *Drosophila* mitochondrial genes. Cells with
a high mitochondrial fraction are likely to be damaged or dying.

``` r
merged_seu$mitoPercent <- PercentageFeatureSet(merged_seu, pattern = "^mt:")
```

``` r
VlnPlot(merged_seu, c("nCount_RNA", "nFeature_RNA", "mitoPercent"), pt.size = 0.2, ncol = 1)
```

![](Ovary_cell_subset_files/figure-gfm/qc-plots-raw-1.png)<!-- -->

## Filtering

Cells with ≥5% mitochondrial reads are removed first. Then, within each
sample, cells more than 3 median absolute deviations (MADs) from the
sample median for the number of detected genes (`nFeature_RNA`) or total
counts (`nCount_RNA`) are removed. Using per-sample MADs instead of a
fixed cutoff lets each sample get its own threshold.

The MADs are calculated on the log scale (`log = TRUE`). Counts and gene
numbers are strongly right-skewed, and on the raw scale the large spread
makes the lower cutoff meaningless (for total counts it falls below
zero). On the log scale the distributions are roughly symmetric, so each
sample gets a real minimum for both depth and complexity. The cutoffs in
the table below are converted back to the original scale.

``` r
# remove cells with >=5% mitochondrial reads
merged_seu <- subset(merged_seu, subset = mitoPercent < 5)

all_cells_to_keep <- c()
samples <- unique(merged_seu$orig.ident)

for (s in samples) {
  subset_obj <- subset(merged_seu, subset = orig.ident == s)

  keep_nFeature <- !isOutlier(subset_obj$nFeature_RNA, nmads = 3, type = "both", log = TRUE)
  keep_nCount   <- !isOutlier(subset_obj$nCount_RNA,   nmads = 3, type = "both", log = TRUE)

  keep_cells <- colnames(subset_obj)[keep_nFeature & keep_nCount]
  all_cells_to_keep <- c(all_cells_to_keep, keep_cells)
}

filtered_merged <- subset(merged_seu, cells = all_cells_to_keep)
```

### MAD thresholds per sample

``` r
mad_thresholds <- lapply(samples, function(s) {
  meta <- merged_seu@meta.data[merged_seu$orig.ident == s, ]
  f <- attr(isOutlier(meta$nFeature_RNA, nmads = 3, type = "both", log = TRUE), "thresholds")
  c <- attr(isOutlier(meta$nCount_RNA,   nmads = 3, type = "both", log = TRUE), "thresholds")
  data.frame(
    sample         = s,
    nFeature_lower = round(f["lower"]),
    nFeature_upper = round(f["higher"]),
    nCount_lower   = round(c["lower"]),
    nCount_upper   = round(c["higher"]),
    cells_before   = nrow(meta),
    cells_after    = sum(filtered_merged$orig.ident == s)
  )
})
mad_thresholds <- do.call(rbind, mad_thresholds)
rownames(mad_thresholds) <- NULL
knitr::kable(mad_thresholds)
```

| sample | nFeature_lower | nFeature_upper | nCount_lower | nCount_upper | cells_before | cells_after |
|:---|---:|---:|---:|---:|---:|---:|
| sample_1 | 1470 | 8515 | 3410 | 371623 | 531 | 527 |
| sample_2 | 846 | 3971 | 2215 | 48160 | 10310 | 10198 |
| sample_3 | 1252 | 5201 | 4713 | 121157 | 8305 | 6964 |

### After filtering

``` r
length(Cells(filtered_merged))
```

    ## [1] 17689

``` r
table(filtered_merged$orig.ident)
```

    ## 
    ## sample_1 sample_2 sample_3 
    ##      527    10198     6964

``` r
VlnPlot(filtered_merged, c("nCount_RNA", "nFeature_RNA", "mitoPercent"),
        group.by = "orig.ident", pt.size = 0.2, ncol = 1)
```

![](Ovary_cell_subset_files/figure-gfm/qc-plots-filtered-1.png)<!-- -->

# Doublet removal (scDblFinder)

Doublets are called separately for each sample, and only singlets are
kept.

``` r
set.seed(123)  # scDblFinder is stochastic; this makes doublet calls reproducible

obj1 <- subset(filtered_merged, subset = orig.ident == "sample_1")
sce1 <- scDblFinder(as.SingleCellExperiment(obj1))
sce1
```

    ## class: SingleCellExperiment 
    ## dim: 13933 527 
    ## metadata(1): scDblFinder.threshold
    ## assays(1): counts
    ## rownames(13933): Myo81F Pzl ... RFP eGFP
    ## rowData names(1): scDblFinder.selected
    ## colnames(527): sample1_AAACCTGAGTGCTGCC-1 sample1_AAACCTGGTAAGAGAG-1
    ##   ... sample1_TTGGCAATCATCTGCC-1 sample1_TTTATGCCACGTCAGC-1
    ## colData names(9): orig.ident nCount_RNA ... scDblFinder.weighted
    ##   scDblFinder.cxds_score
    ## reducedDimNames(0):
    ## mainExpName: RNA
    ## altExpNames(0):

``` r
obj2 <- subset(filtered_merged, subset = orig.ident == "sample_2")
sce2 <- scDblFinder(as.SingleCellExperiment(obj2))
sce2
```

    ## class: SingleCellExperiment 
    ## dim: 13933 10198 
    ## metadata(1): scDblFinder.threshold
    ## assays(1): counts
    ## rownames(13933): Myo81F Pzl ... RFP eGFP
    ## rowData names(1): scDblFinder.selected
    ## colnames(10198): sample2_AAACCTGAGTGAACGC-1 sample2_AAACCTGCAGACACTT-1
    ##   ... sample2_TTTGTCATCGCAAACT-1 sample2_TTTGTCATCTTCATGT-1
    ## colData names(9): orig.ident nCount_RNA ... scDblFinder.weighted
    ##   scDblFinder.cxds_score
    ## reducedDimNames(0):
    ## mainExpName: RNA
    ## altExpNames(0):

``` r
obj3 <- subset(filtered_merged, subset = orig.ident == "sample_3")
sce3 <- scDblFinder(as.SingleCellExperiment(obj3))
sce3
```

    ## class: SingleCellExperiment 
    ## dim: 13933 6964 
    ## metadata(1): scDblFinder.threshold
    ## assays(1): counts
    ## rownames(13933): Myo81F Pzl ... RFP eGFP
    ## rowData names(1): scDblFinder.selected
    ## colnames(6964): sample3_AAACCTGAGATACACA-1 sample3_AAACCTGAGGCTCATT-1
    ##   ... sample3_TTTGTCATCGTCTGAA-1 sample3_TTTGTCATCGTTTATC-1
    ## colData names(9): orig.ident nCount_RNA ... scDblFinder.weighted
    ##   scDblFinder.cxds_score
    ## reducedDimNames(0):
    ## mainExpName: RNA
    ## altExpNames(0):

``` r
obj1$scDblFinder.class <- colData(sce1)$scDblFinder.class
obj1$scDblFinder.score <- colData(sce1)$scDblFinder.score
obj1 <- subset(obj1, subset = scDblFinder.class == "singlet")

obj2$scDblFinder.class <- colData(sce2)$scDblFinder.class
obj2$scDblFinder.score <- colData(sce2)$scDblFinder.score
obj2 <- subset(obj2, subset = scDblFinder.class == "singlet")

obj3$scDblFinder.class <- colData(sce3)$scDblFinder.class
obj3$scDblFinder.score <- colData(sce3)$scDblFinder.score
obj3 <- subset(obj3, subset = scDblFinder.class == "singlet")
```

# SCTransform per sample

``` r
obj1 <- SCTransform(obj1, verbose = FALSE)
obj2 <- SCTransform(obj2, verbose = FALSE)
obj3 <- SCTransform(obj3, verbose = FALSE)

filtered_merged <- merge(obj1, y = c(obj2, obj3))
filtered_list <- list(obj1, obj2, obj3)
```

``` r
VlnPlot(filtered_merged, c("nCount_RNA", "nFeature_RNA", "mitoPercent"),
        group.by = "orig.ident", pt.size = 0.2, ncol = 1)
```

![](Ovary_cell_subset_files/figure-gfm/post-sct-qc-1.png)<!-- -->

``` r
table(filtered_merged$orig.ident)
```

    ## 
    ## sample_1 sample_2 sample_3 
    ##      510     9132     6380

# Integration (SCT + CCA anchors)

The integrated object is too large (\>2 GB) for knitr’s cache, so it is
saved with `saveRDS()` instead. On later knits it is loaded from that
file. Delete the file to force integration to re-run (for example after
changing QC or doublet settings).

``` r
integrated_file <- "combined_integrated_logMAD.rds"

if (file.exists(integrated_file)) {
  combined <- readRDS(integrated_file)
} else {
  features <- SelectIntegrationFeatures(object.list = filtered_list, nfeatures = 3000)
  filtered_list <- PrepSCTIntegration(object.list = filtered_list, anchor.features = features)

  anchors <- FindIntegrationAnchors(
    object.list = filtered_list,
    normalization.method = "SCT",
    anchor.features = features
  )

  combined <- IntegrateData(
    anchorset = anchors,
    normalization.method = "SCT"
  )

  saveRDS(combined, integrated_file)
  rm(anchors); gc()  # free memory; anchors are not needed downstream
}
```

## Dimensionality reduction and clustering

``` r
DefaultAssay(combined) <- "integrated"
combined <- RunPCA(combined)
combined
```

    ## An object of class Seurat 
    ## 26357 features across 16022 samples within 3 assays 
    ## Active assay: integrated (3000 features, 3000 variable features)
    ##  2 layers present: data, scale.data
    ##  2 other assays present: RNA, SCT
    ##  1 dimensional reduction calculated: pca

``` r
ElbowPlot(combined, ndims = 50)
```

![](Ovary_cell_subset_files/figure-gfm/dimred-1.png)<!-- -->

``` r
combined <- FindNeighbors(combined, dims = 1:35)
combined <- FindClusters(combined, resolution = 1.8)
```

    ## Modularity Optimizer version 1.3.0 by Ludo Waltman and Nees Jan van Eck
    ## 
    ## Number of nodes: 16022
    ## Number of edges: 569406
    ## 
    ## Running Louvain algorithm...
    ## Maximum modularity in 10 random starts: 0.7941
    ## Number of communities: 25
    ## Elapsed time: 1 seconds

``` r
set.seed(123)
combined <- RunUMAP(combined, dims = 1:35)
DimPlot(combined, reduction = "umap", label = TRUE)
```

![](Ovary_cell_subset_files/figure-gfm/dimred-2.png)<!-- -->

# Marker gene exploration

``` r
DefaultAssay(combined) <- "SCT"
```

## Germ cell marker

``` r
FeaturePlot(combined, c("vas"))
```

![](Ovary_cell_subset_files/figure-gfm/markers-germ-1.png)<!-- -->

## Somatic cell markers

``` r
FeaturePlot(combined, c("tj", "mamo"))
```

![](Ovary_cell_subset_files/figure-gfm/markers-somatic-1.png)<!-- -->

## TF markers

``` r
FeaturePlot(combined, c("CG14401", "CG32170", "CG5001", "CG10311"))
```

![](Ovary_cell_subset_files/figure-gfm/markers-tf-1.png)<!-- -->

## CC markers

``` r
FeaturePlot(combined, c("Cpr78E", "Tsp42Ek", "CG34398", "Cyp6a9"))
```

![](Ovary_cell_subset_files/figure-gfm/markers-cc-1.png)<!-- -->

## FSC/pre-FC markers

``` r
FeaturePlot(combined, c("AdamTS-A", "Fas3", "CG1136", "eya"))
```

![](Ovary_cell_subset_files/figure-gfm/markers-fsc-1.png)<!-- -->

## Anterior/central/posterior escort cell markers

``` r
FeaturePlot(combined, c("fax", "NetA", "Notum", "laza", "Wnt4", "hh", "ptc", "nLaz",
                        "wun2", "dpr17", "GstE2", "santa-maria", "so"))
```

![](Ovary_cell_subset_files/figure-gfm/markers-ec-1.png)<!-- -->

# Follicle and polar cell subset

On the UMAP, the follicle cells sit very close to the escort cells but
still form a separate group, which can be recognized by its two “horns”.
Clusters 17 and 22 (at resolution 1.8) cover the follicle cells and
polar cells.

``` r
follicle_cells <- subset(x = combined, idents = c(17, 22))
follicle_cells
```

    ## An object of class Seurat 
    ## 26357 features across 498 samples within 3 assays 
    ## Active assay: SCT (9424 features, 0 variable features)
    ##  3 layers present: counts, data, scale.data
    ##  2 other assays present: RNA, integrated
    ##  2 dimensional reductions calculated: pca, umap

``` r
DimPlot(follicle_cells, reduction = "umap")
```

![](Ovary_cell_subset_files/figure-gfm/follicle-subset-1.png)<!-- -->

## Sub-clustering

The subset is re-clustered at a low resolution, using the neighbour
graph from the full dataset, to separate the populations within it.

``` r
follicle_cells <- FindClusters(follicle_cells, graph.name = "integrated_snn", resolution = 0.2)
```

    ## Modularity Optimizer version 1.3.0 by Ludo Waltman and Nees Jan van Eck
    ## 
    ## Number of nodes: 498
    ## Number of edges: 15837
    ## 
    ## Running Louvain algorithm...
    ## Maximum modularity in 10 random starts: 0.8769
    ## Number of communities: 3
    ## Elapsed time: 0 seconds

``` r
DimPlot(follicle_cells, reduction = "umap", label = TRUE)
```

![](Ovary_cell_subset_files/figure-gfm/follicle-recluster-1.png)<!-- -->

``` r
FeaturePlot(follicle_cells, c("AdamTS-A", "Fas3", "CG1136", "eya"))
```

![](Ovary_cell_subset_files/figure-gfm/follicle-fsc-markers-1.png)<!-- -->

*upd1* (polar cells) and *cas* and *zfh1* (stalk cells) are used to
select the sub-clusters along the trajectory from pre-follicle cells to
polar cells for the regulatory network analysis. Of the two “horns” in
the subset, the one expressing *upd1* contains the polar cells and the
one expressing *zfh1* contains the stalk cells.

``` r
FeaturePlot(follicle_cells, c("cas", "upd1", "zfh1"))
```

![](Ovary_cell_subset_files/figure-gfm/follicle-markers-1.png)<!-- -->

## Final selection

Sub-clusters 0 and 1 are kept for the trajectory from pre-follicle cells
to polar cells.

``` r
follicle_cells <- subset(x = follicle_cells, idents = c(0, 1))
follicle_cells
```

    ## An object of class Seurat 
    ## 26357 features across 422 samples within 3 assays 
    ## Active assay: SCT (9424 features, 0 variable features)
    ##  3 layers present: counts, data, scale.data
    ##  2 other assays present: RNA, integrated
    ##  2 dimensional reductions calculated: pca, umap

``` r
DimPlot(follicle_cells, reduction = "umap")
```

![](Ovary_cell_subset_files/figure-gfm/follicle-final-1.png)<!-- -->

# Escort cell subset

Escort cells are in cluster 19.

``` r
escort_cells <- subset(x = combined, idents = 19)
escort_cells
```

    ## An object of class Seurat 
    ## 26357 features across 283 samples within 3 assays 
    ## Active assay: SCT (9424 features, 0 variable features)
    ##  3 layers present: counts, data, scale.data
    ##  2 other assays present: RNA, integrated
    ##  2 dimensional reductions calculated: pca, umap

``` r
DimPlot(escort_cells, reduction = "umap")
```

![](Ovary_cell_subset_files/figure-gfm/escort-subset-1.png)<!-- -->

# Germ cell subset

Germ cells, marked by *vas*, are in clusters 20 and 21.

``` r
germ_cells <- subset(combined, idents = c(20, 21))
germ_cells
```

    ## An object of class Seurat 
    ## 26357 features across 382 samples within 3 assays 
    ## Active assay: SCT (9424 features, 0 variable features)
    ##  3 layers present: counts, data, scale.data
    ##  2 other assays present: RNA, integrated
    ##  2 dimensional reductions calculated: pca, umap

``` r
DimPlot(germ_cells, reduction = "umap")
```

![](Ovary_cell_subset_files/figure-gfm/germ-subset-1.png)<!-- -->

``` r
FeaturePlot(germ_cells, "vas")
```

![](Ovary_cell_subset_files/figure-gfm/germ-subset-2.png)<!-- -->

# Save subsets

``` r
saveRDS(follicle_cells, "preFC_FC_polC.rds")
saveRDS(escort_cells, "escort_cells.rds")
saveRDS(germ_cells, "germ_cells.rds")
```

# Session info

R and package versions used for this analysis:

``` r
sessionInfo()
```

    ## R version 4.6.0 (2026-04-24)
    ## Platform: aarch64-apple-darwin23
    ## Running under: macOS Tahoe 26.6.2
    ## 
    ## Matrix products: default
    ## BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: America/New_York
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] future_1.70.0               glmGamPoi_1.24.0           
    ##  [3] scDblFinder_1.26.0          scuttle_1.22.0             
    ##  [5] SingleCellExperiment_1.34.0 SummarizedExperiment_1.42.0
    ##  [7] Biobase_2.72.0              GenomicRanges_1.64.0       
    ##  [9] Seqinfo_1.2.0               IRanges_2.46.0             
    ## [11] S4Vectors_0.50.0            BiocGenerics_0.58.0        
    ## [13] generics_0.1.4              MatrixGenerics_1.24.0      
    ## [15] matrixStats_1.5.0           Seurat_5.5.0               
    ## [17] SeuratObject_5.4.0          sp_2.2-1                   
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] RcppAnnoy_0.0.23          splines_4.6.0            
    ##   [3] later_1.4.8               BiocIO_1.22.0            
    ##   [5] bitops_1.0-9              R.oo_1.27.1              
    ##   [7] tibble_3.3.1              polyclip_1.10-7          
    ##   [9] XML_3.99-0.23             fastDummies_1.7.6        
    ##  [11] lifecycle_1.0.5           edgeR_4.10.0             
    ##  [13] globals_0.19.1            lattice_0.22-9           
    ##  [15] MASS_7.3-65               magrittr_2.0.5           
    ##  [17] limma_3.68.2              plotly_4.12.0            
    ##  [19] rmarkdown_2.31            yaml_2.3.12              
    ##  [21] metapod_1.20.0            httpuv_1.6.17            
    ##  [23] otel_0.2.0                sctransform_0.4.3        
    ##  [25] spam_2.11-3               spatstat.sparse_3.1-0    
    ##  [27] reticulate_1.46.0         cowplot_1.2.0            
    ##  [29] pbapply_1.7-4             RColorBrewer_1.1-3       
    ##  [31] abind_1.4-8               Rtsne_0.17               
    ##  [33] R.utils_2.13.0            purrr_1.2.2              
    ##  [35] RCurl_1.98-1.18           ggrepel_0.9.8            
    ##  [37] irlba_2.3.7               listenv_0.10.1           
    ##  [39] spatstat.utils_3.2-2      goftest_1.2-3            
    ##  [41] RSpectra_0.16-2           dqrng_0.4.1              
    ##  [43] spatstat.random_3.4-5     fitdistrplus_1.2-6       
    ##  [45] parallelly_1.47.0         DelayedMatrixStats_1.34.0
    ##  [47] codetools_0.2-20          DelayedArray_0.38.1      
    ##  [49] tidyselect_1.2.1          UCSC.utils_1.7.1         
    ##  [51] farver_2.1.2              ScaledMatrix_1.20.0      
    ##  [53] viridis_0.6.5             spatstat.explore_3.8-0   
    ##  [55] GenomicAlignments_1.48.0  jsonlite_2.0.0           
    ##  [57] BiocNeighbors_2.6.0       progressr_0.19.0         
    ##  [59] ggridges_0.5.7            survival_3.8-6           
    ##  [61] scater_1.40.0             tools_4.6.0              
    ##  [63] ica_1.0-3                 Rcpp_1.1.1-1.1           
    ##  [65] glue_1.8.1                gridExtra_2.3            
    ##  [67] SparseArray_1.12.2        xfun_0.57                
    ##  [69] GenomeInfoDb_1.48.0       dplyr_1.2.1              
    ##  [71] withr_3.0.2               fastmap_1.2.0            
    ##  [73] bluster_1.22.0            digest_0.6.39            
    ##  [75] rsvd_1.0.5                R6_2.6.1                 
    ##  [77] mime_0.13                 scattermore_1.2          
    ##  [79] tensor_1.5.1              dichromat_2.0-0.1        
    ##  [81] spatstat.data_3.1-9       R.methodsS3_1.8.2        
    ##  [83] cigarillo_1.2.0           tidyr_1.3.2              
    ##  [85] data.table_1.18.4         rtracklayer_1.72.0       
    ##  [87] httr_1.4.8                htmlwidgets_1.6.4        
    ##  [89] S4Arrays_1.12.0           uwot_0.2.4               
    ##  [91] pkgconfig_2.0.3           gtable_0.3.6             
    ##  [93] lmtest_0.9-40             S7_0.2.2                 
    ##  [95] XVector_0.52.0            htmltools_0.5.9          
    ##  [97] dotCall64_1.2             scales_1.4.0             
    ##  [99] png_0.1-9                 spatstat.univar_3.1-7    
    ## [101] scran_1.40.0              knitr_1.51               
    ## [103] rstudioapi_0.18.0         reshape2_1.4.5           
    ## [105] rjson_0.2.23              nlme_3.1-169             
    ## [107] curl_7.1.0                zoo_1.8-15               
    ## [109] stringr_1.6.0             KernSmooth_2.23-26       
    ## [111] parallel_4.6.0            miniUI_0.1.2             
    ## [113] vipor_0.4.7               ggrastr_1.0.2            
    ## [115] restfulr_0.0.16           pillar_1.11.1            
    ## [117] grid_4.6.0                vctrs_0.7.3              
    ## [119] RANN_2.6.2                promises_1.5.0           
    ## [121] BiocSingular_1.28.0       beachmat_2.28.0          
    ## [123] xtable_1.8-8              cluster_2.1.8.2          
    ## [125] beeswarm_0.4.0            evaluate_1.0.5           
    ## [127] locfit_1.5-9.12           cli_3.6.6                
    ## [129] compiler_4.6.0            Rsamtools_2.28.0         
    ## [131] rlang_1.2.0               crayon_1.5.3             
    ## [133] future.apply_1.20.2       labeling_0.4.3           
    ## [135] plyr_1.8.9                ggbeeswarm_0.7.3         
    ## [137] stringi_1.8.7             viridisLite_0.4.3        
    ## [139] deldir_2.0-4              BiocParallel_1.46.0      
    ## [141] Biostrings_2.80.0         lazyeval_0.2.3           
    ## [143] spatstat.geom_3.7-3       Matrix_1.7-5             
    ## [145] RcppHNSW_0.6.0            patchwork_1.3.2          
    ## [147] sparseMatrixStats_1.24.0  ggplot2_4.0.3            
    ## [149] statmod_1.5.1             shiny_1.13.0             
    ## [151] ROCR_1.0-12               igraph_2.3.1             
    ## [153] xgboost_3.2.1.1
