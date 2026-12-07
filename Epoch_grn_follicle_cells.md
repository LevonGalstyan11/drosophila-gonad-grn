Gene Regulatory Network Analysis of Follicle Cell Differentiation
================
Levon Galstyan
December 6, 2026

# Overview

This analysis builds dynamic gene regulatory networks (GRNs) along the
differentiation trajectory from pre-follicle cells to polar cells in the
adult *Drosophila* ovary. It starts from the follicle and polar cell
subset saved in the cell selection analysis
(`ovary_cell_type_selection.md`, saved as `preFC_FC_polC.rds`).

The steps are:

1.  Build a trajectory with Monocle 3 and order the cells in pseudotime.
2.  Find genes that change dynamically along pseudotime with epoch.
3.  Reconstruct a GRN between transcription factors (TFs) and dynamic
    genes.
4.  Split the trajectory into epochs and extract the network active in
    each epoch.
5.  Rank the most influential TFs and plot the networks.
 
## Method

Gene regulatory network analysis was performed with epoch. First, genes whose
expression changes significantly along pseudotime (dynamically expressed genes)
are identified by fitting a generalized additive model for each gene, and genes
with constant expression are excluded.

Next, an initial network is inferred with a context likelihood of relatedness
(CLR)-like approach. The strength of the Pearson correlation is computed between
all pairs of dynamically expressed genes, and for each gene, the distribution of
its correlations with all other genes is used as its background. Each
transcription factor and target gene correlation is then compared separately
with the background distribution of the transcription factor and with that of
the target gene, giving two z-scores, which are combined into a single score. Links whose
combined score is above 3 are kept. The cutoff applies to the combined value
rather than to each z-score separately, so a link can pass when one z-score is
high on its own or when both are moderately high. Judging each correlation
against the background of the genes involved reduces false links from genes
that correlate broadly with many others.

These links are then refined by cross-weighting. For each transcription factor
and target pair, the cross-correlation of their expression is computed across a
range of time lags along pseudotime, and the lag with the highest correlation is
taken as the offset between them. Links whose timing does not fit direct
regulation, such as a long delay between transcription factor and target
expression, are down-weighted. This reduces false positives caused by indirect
or implausible interactions.

Pseudotime is then divided into consecutive stages (epochs), and the network is
split into the links active within and between each epoch. Finally, the
importance of each transcription factor in each epoch network is ranked using
PageRank, betweenness and degree

# Libraries

``` r
library(Seurat)
library(SeuratWrappers)  # as.cell_data_set()
library(monocle3)        # trajectory and pseudotime
library(epoch)           # dynamic GRN reconstruction
library(dplyr)           # left_join()
library(ggplot2)         # plot titles and themes
```

# Input files

``` r
follicle_file <- "preFC_FC_polC.rds"                                  # from the cell selection analysis
tf_file       <- "~/Downloads/GSE131971/Trasncription_factors.txt"    # list of Drosophila TFs (FlyBase IDs)
gene_id_file  <- "/Users/vandorenlab/biomart_geneid_gene_name.txt"    # FlyBase ID to gene name table
```

# Load the follicle and polar cell subset

``` r
follicle_cells <- readRDS(follicle_file)
follicle_cells
```

    ## An object of class Seurat 
    ## 26357 features across 422 samples within 3 assays 
    ## Active assay: SCT (9424 features, 0 variable features)
    ##  3 layers present: counts, data, scale.data
    ##  2 other assays present: RNA, integrated
    ##  2 dimensional reductions calculated: pca, umap

``` r
DefaultAssay(follicle_cells)
```

    ## [1] "SCT"

``` r
DimPlot(follicle_cells, label = TRUE)
```

![](Epoch_grn_follicle_cells_files/figure-gfm/load-data-1.png)<!-- -->

``` r
DimPlot(follicle_cells, group.by = "orig.ident")
```

![](Epoch_grn_follicle_cells_files/figure-gfm/load-data-2.png)<!-- -->

## FSC/pre-FC markers

``` r
FeaturePlot(follicle_cells, c("AdamTS-A", "Fas3", "CG1136", "eya"))
```

![](Epoch_grn_follicle_cells_files/figure-gfm/fsc-markers-1.png)<!-- -->

# Trajectory with Monocle 3

## Convert to a Monocle object

The Seurat object is converted to a Monocle `cell_data_set`. The
clusters and UMAP from Seurat are carried over, and all cells are put in
a single partition so that Monocle builds one connected trajectory.

``` r
monocle_object <- as.cell_data_set(follicle_cells)

# all cells in one partition
recreate.partition <- rep(1, length(monocle_object@colData@rownames))
names(recreate.partition) <- monocle_object@colData@rownames
recreate.partition <- as.factor(recreate.partition)
monocle_object@clusters$UMAP$partitions <- recreate.partition

# Seurat clusters
list_cluster <- follicle_cells@active.ident
monocle_object@clusters$UMAP$clusters <- list_cluster

# Seurat UMAP coordinates
monocle_object@int_colData@listData$reducedDims$UMAP <- follicle_cells@reductions$umap@cell.embeddings
```

``` r
plot_cells(monocle_object, color_cells_by = "cluster",
           label_groups_by_cluster = FALSE, group_label_size = 5) +
  theme(legend.position = "right")
```

![](Epoch_grn_follicle_cells_files/figure-gfm/monocle-clusters-1.png)<!-- -->

## Learn the trajectory graph

``` r
set.seed(123)
monocle_object <- learn_graph(monocle_object, use_partition = FALSE)
```

    ##   |                                                                              |                                                                      |   0%  |                                                                              |======================================================================| 100%

``` r
plot_cells(monocle_object, color_cells_by = "cluster",
           label_groups_by_cluster = FALSE,
           label_branch_points = TRUE, label_roots = FALSE, label_leaves = TRUE,
           group_label_size = 5)
```

![](Epoch_grn_follicle_cells_files/figure-gfm/learn-graph-1.png)<!-- -->

## Order the cells in pseudotime

The trajectory starts at the pre-follicle cells. The root is set at the
upper tip of the trajectory in cluster 0, where the pre-follicle / FSC
markers are expressed. It is chosen in code rather than by clicking, so
the choice is reproducible.

``` r
# tips (ends) of the trajectory
g      <- principal_graph(monocle_object)[["UMAP"]]
leaves <- names(which(igraph::degree(g) == 1))

# UMAP position of each tip
coords <- t(monocle_object@principal_graph_aux[["UMAP"]]$dp_mst)
coords[leaves, ]
```

    ##        umap_1    umap_2
    ## Y_1  7.824141 -5.890372
    ## Y_3  8.973256 -8.127964
    ## Y_48 8.238581 -5.545773

``` r
# root = the tip highest up on the UMAP
root_node <- leaves[which.max(coords[leaves, 2])]
root_node
```

    ## [1] "Y_48"

``` r
monocle_object <- order_cells(monocle_object, root_pr_nodes = root_node)
```

``` r
plot_cells(monocle_object, color_cells_by = "pseudotime",
           label_roots = TRUE, label_leaves = TRUE, label_branch_points = TRUE) +
  labs(title = "Follicle cell progression across pseudotime")
```

![](Epoch_grn_follicle_cells_files/figure-gfm/pseudotime-plots-1.png)<!-- -->

``` r
plot_cells(monocle_object, color_cells_by = "cluster",
           label_groups_by_cluster = TRUE, group_label_size = 8)
```

![](Epoch_grn_follicle_cells_files/figure-gfm/pseudotime-plots-2.png)<!-- -->

## Pseudotime table

``` r
monocle_object$monocle3_pseudotime <- pseudotime(monocle_object)
data.pseudo <- as.data.frame(colData(monocle_object))

head(data.pseudo)
```

    ##                            orig.ident nCount_RNA nFeature_RNA mitoPercent
    ## sample1_AAAGCAACAATGAAAC-1   sample_1      25448         3888    3.061144
    ## sample1_ACGATACGTCGCCATG-1   sample_1      46390         4140    2.272041
    ## sample1_ATCTGCCCATGTTGAC-1   sample_1      32116         3545    2.179599
    ## sample1_CACTCCACAAGCCGCT-1   sample_1      44959         4218    2.359928
    ## sample1_GCAATCAGTGCCTGTG-1   sample_1      28264         3134    3.177187
    ## sample1_GCATGATTCCTCAATT-1   sample_1      18777         2679    2.353944
    ##                            scDblFinder.class scDblFinder.score nCount_SCT
    ## sample1_AAAGCAACAATGAAAC-1           singlet        0.28275511      33029
    ## sample1_ACGATACGTCGCCATG-1           singlet        0.38948494      34440
    ## sample1_ATCTGCCCATGTTGAC-1           singlet        0.18682091      33501
    ## sample1_CACTCCACAAGCCGCT-1           singlet        0.10511880      34525
    ## sample1_GCAATCAGTGCCTGTG-1           singlet        0.08952069      33376
    ## sample1_GCATGATTCCTCAATT-1           singlet        0.10714609      33649
    ##                            nFeature_SCT integrated_snn_res.1.8 seurat_clusters
    ## sample1_AAAGCAACAATGAAAC-1         3878                     17               0
    ## sample1_ACGATACGTCGCCATG-1         4111                     22               1
    ## sample1_ATCTGCCCATGTTGAC-1         3531                     17               0
    ## sample1_CACTCCACAAGCCGCT-1         4200                     22               1
    ## sample1_GCAATCAGTGCCTGTG-1         3121                     22               1
    ## sample1_GCATGATTCCTCAATT-1         2720                     17               0
    ##                            integrated_snn_res.0.2 ident Size_Factor
    ## sample1_AAAGCAACAATGAAAC-1                      0     0       33029
    ## sample1_ACGATACGTCGCCATG-1                      1     1       34440
    ## sample1_ATCTGCCCATGTTGAC-1                      0     0       33501
    ## sample1_CACTCCACAAGCCGCT-1                      1     1       34525
    ## sample1_GCAATCAGTGCCTGTG-1                      1     1       33376
    ## sample1_GCATGATTCCTCAATT-1                      0     0       33649
    ##                            monocle3_pseudotime
    ## sample1_AAAGCAACAATGAAAC-1           1.0640564
    ## sample1_ACGATACGTCGCCATG-1           3.3531107
    ## sample1_ATCTGCCCATGTTGAC-1           0.6899617
    ## sample1_CACTCCACAAGCCGCT-1           3.5518645
    ## sample1_GCAATCAGTGCCTGTG-1           3.5539206
    ## sample1_GCATGATTCCTCAATT-1           1.3627711

``` r
summary(data.pseudo$monocle3_pseudotime)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.0000  0.6242  1.4675  1.5396  2.1426  3.6960

# Gene regulatory network with epoch

## Expression data

SCTransform-normalized expression, with cells in the same order as the
pseudotime table.

``` r
sampTab <- data.pseudo

expDat <- GetAssayData(follicle_cells, assay = "SCT", layer = "data")
expDat <- expDat[, rownames(sampTab)]

all(rownames(sampTab) == colnames(expDat))  # cells match
```

    ## [1] TRUE

``` r
dim(expDat)
```

    ## [1] 9424  422

## Transcription factors

The *Drosophila* TF list (FlyBase IDs) is converted to gene names to
match the expression data.

``` r
dmTFs <- read.table(tf_file)
colnames(dmTFs) <- "flybase_id"

biomart_geneid_gene_name <- read.csv(gene_id_file)
colnames(biomart_geneid_gene_name) <- c("flybase_id", "gene_name")

dmTFs <- left_join(dmTFs, biomart_geneid_gene_name, by = "flybase_id")
dmTFs <- dmTFs$gene_name
dmTFs <- dmTFs[!is.na(dmTFs)]

length(dmTFs)
```

    ## [1] 627

## Dynamically expressed genes

Genes whose expression changes along pseudotime (p \< 0.05).

``` r
xdyn <- findDynGenes(expDat = expDat, sampTab = sampTab,
                     group_column = "ident", pseudotime_column = "monocle3_pseudotime")
```

    ## starting gammma...

``` r
pThresh <- 0.05
dgenes <- names(xdyn$genes)[xdyn$genes < pThresh]
dgenes <- dgenes[!is.na(dgenes)]

length(dgenes)
```

    ## [1] 2598

## Static GRN reconstruction

TF–target links are inferred from Pearson correlation (z-score threshold
3) and then refined with cross-weighting, which uses the timing of
expression along pseudotime.

``` r
expDat_mat <- as.matrix(expDat)

grnDF <- reconstructGRN(expDat_mat, dmTFs, dgenes, method = "pearson", zThresh = 3)
grnDF <- crossweight(grnDF, expDat_mat, xdyn, filter_thresh = 0)

head(grnDF, 10)
```

    ##         TG              TF   zscore      corr      offset weighted_score
    ## 1   Tim17b              D1 3.788915 0.5523231   0.2857143       3.788915
    ## 2   Tim17b            HmgZ 3.237688 0.4926289   4.2142857       3.237688
    ## 3   Tim17b           maf-S 3.670702 0.4804188  -5.1964286       3.670702
    ## 4  CG12581             brk 3.703246 0.2011838   6.6964286       3.703246
    ## 5  CG12581          CG9932 5.395646 0.2423631 -13.6071429       5.395646
    ## 6  CG12581    E(spl)m3-HLH 3.987911 0.2147379  -1.4107143       3.987911
    ## 7  CG12581    E(spl)m7-HLH 5.514169 0.2457299  -1.1428571       5.514169
    ## 8  CG12581 E(spl)mbeta-HLH 3.053602 0.1942930  -2.0178571       3.053602
    ## 9  CG12581             elB 3.689698 0.1954740   5.4107143       3.689698
    ## 10 CG12581             fru 3.530037 0.1907706  -5.1250000       3.530037

## Dynamic network extraction

The trajectory is split into 4 epochs along pseudotime, genes are
assigned to the epochs where they are active, and the static network is
split into the links active within and between epochs.

``` r
xdyn$genes <- xdyn$genes[!is.na(xdyn$genes)]

xdyn <- define_epochs(xdyn, expDat_mat, method = "pseudotime", num_epochs = 4)
epoch_assignments <- assign_epochs(expDat_mat, dynRes = xdyn)
```

    ## There are  1075  orphan genes

``` r
dynamic_grn <- epochGRN(grnDF, epoch_assignments)
```

    ##     from     to           name
    ## 1 epoch1 epoch2 epoch1..epoch2
    ## 2 epoch2 epoch3 epoch2..epoch3
    ## 3 epoch3 epoch4 epoch3..epoch4
    ## 4 epoch1 epoch1 epoch1..epoch1
    ## 5 epoch2 epoch2 epoch2..epoch2
    ## 6 epoch3 epoch3 epoch3..epoch3
    ## 7 epoch4 epoch4 epoch4..epoch4

``` r
names(dynamic_grn)
```

    ## [1] "epoch1..epoch2" "epoch2..epoch3" "epoch3..epoch4" "epoch1..epoch1"
    ## [5] "epoch2..epoch2" "epoch3..epoch3" "epoch4..epoch4"

## Dynamic TFs along pseudotime

Smoothed expression of the dynamically expressed TFs along pseudotime.
This also helps to check the epoch assignments.

``` r
ccells <- xdyn$cells
expSmoothed <- grnKsmooth(expDat, ccells, BW = 0.03)

tfstoplot <- intersect(dgenes, dmTFs)
dynTFs <- xdyn
dynTFs$genes <- dynTFs$genes[names(dynTFs$genes) %in% tfstoplot]

hm_dyn(expSmoothed, dynTFs, topX = 50)
```

![](Epoch_grn_follicle_cells_files/figure-gfm/tf-heatmap-1.png)<!-- -->

``` r
hm_dyn(expSmoothed, dynTFs, topX = 100)
```

![](Epoch_grn_follicle_cells_files/figure-gfm/tf-heatmap-2.png)<!-- -->

# Network analysis

## Influential TFs

TFs are ranked by PageRank, and by betweenness and degree, in each epoch
network.

``` r
gene_rank <- compute_pagerank(dynamic_grn, weight_column = "weighted_score")
another_gene_rank <- compute_betweenness_degree(dynamic_grn, weight_column = "weighted_score")
```

## Interaction types and communities

``` r
dynamic_grn <- add_interaction_type(dynamic_grn)
head(dynamic_grn$epoch2..epoch3)
```

    ##         TG   TF   zscore      corr     offset weighted_score interaction
    ## 94   corto  crc 3.956744 0.1615116  14.714286       1.717488  activation
    ## 99   corto  fru 4.914012 0.2529446 -26.946429       4.914012  activation
    ## 102  corto mamo 7.107505 0.3657816  -9.875000       7.107505  activation
    ## 103  corto  psq 4.879853 0.3078145   7.607143       4.879853  activation
    ## 104  corto   sd 4.243373 0.2938254 -11.267857       4.243373  activation
    ## 152 mRpL44   D1 3.628697 0.4437891   7.928571       3.628697  activation

``` r
community_assignments <- find_communities(dynamic_grn)
head(community_assignments$epoch3..epoch3)
```

    ##      gene communities
    ## 1  Tim17b           1
    ## 2 CG12581           2
    ## 3 CG14641           1
    ## 4 CG14646           3
    ## 5 CG34112           4
    ## 6  eIF3f1           2

## Network plots per epoch

TF-only networks for each epoch. Nodes are coloured by community and
faded by betweenness.

``` r
set.seed(123)
plot_dynnet_detail(dynamic_grn, tfs = dmTFs, only_TFs = TRUE, order = c("epoch1..epoch1"), compute_betweenness = TRUE)
```

![](Epoch_grn_follicle_cells_files/figure-gfm/network-plots-1.png)<!-- -->

``` r
plot_dynnet_detail(dynamic_grn, tfs = dmTFs, only_TFs = TRUE, order = c("epoch2..epoch2"), compute_betweenness = TRUE)
```

![](Epoch_grn_follicle_cells_files/figure-gfm/network-plots-2.png)<!-- -->

``` r
plot_dynnet_detail(dynamic_grn, tfs = dmTFs, only_TFs = TRUE, order = c("epoch3..epoch3"), compute_betweenness = TRUE)
```

![](Epoch_grn_follicle_cells_files/figure-gfm/network-plots-3.png)<!-- -->

``` r
plot_dynnet_detail(dynamic_grn, tfs = dmTFs, only_TFs = TRUE, order = c("epoch4..epoch4"), compute_betweenness = TRUE)
```

![](Epoch_grn_follicle_cells_files/figure-gfm/network-plots-4.png)<!-- -->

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
    ## [1] splines   stats4    stats     graphics  grDevices utils     datasets 
    ## [8] methods   base     
    ## 
    ## other attached packages:
    ##  [1] dplyr_1.2.1                 epoch_0.0.0.9000           
    ##  [3] viridis_0.6.5               viridisLite_0.4.3          
    ##  [5] gridExtra_2.3               ggnetwork_0.5.14           
    ##  [7] DescTools_0.99.60           GENIE3_1.34.0              
    ##  [9] RColorBrewer_1.1-3          pheatmap_1.0.13            
    ## [11] minet_3.70.0                gam_1.22-7                 
    ## [13] foreach_1.5.2               loomR_0.2.1.9000           
    ## [15] hdf5r_1.3.12                R6_2.6.1                   
    ## [17] igraph_2.3.1                ggplot2_4.0.3              
    ## [19] reshape2_1.4.5              monocle3_1.4.27            
    ## [21] SingleCellExperiment_1.34.0 SummarizedExperiment_1.42.0
    ## [23] GenomicRanges_1.64.0        Seqinfo_1.2.0              
    ## [25] IRanges_2.46.0              S4Vectors_0.50.0           
    ## [27] MatrixGenerics_1.24.0       matrixStats_1.5.0          
    ## [29] Biobase_2.72.0              BiocGenerics_0.58.0        
    ## [31] generics_0.1.4              SeuratWrappers_0.4.0       
    ## [33] Seurat_5.5.0                SeuratObject_5.4.0         
    ## [35] sp_2.2-1                   
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] RcppAnnoy_0.0.23       later_1.4.8            cellranger_1.1.0      
    ##   [4] tibble_3.3.1           R.oo_1.27.1            polyclip_1.10-7       
    ##   [7] fastDummies_1.7.6      lifecycle_1.0.5        Rdpack_2.6.6          
    ##  [10] globals_0.19.1         lattice_0.22-9         MASS_7.3-65           
    ##  [13] magrittr_2.0.5         plotly_4.12.0          rmarkdown_2.31        
    ##  [16] yaml_2.3.12            remotes_2.5.0          httpuv_1.6.17         
    ##  [19] otel_0.2.0             sctransform_0.4.3      spam_2.11-3           
    ##  [22] spatstat.sparse_3.1-0  reticulate_1.46.0      gld_2.6.8             
    ##  [25] cowplot_1.2.0          pbapply_1.7-4          minqa_1.2.8           
    ##  [28] abind_1.4-8            expm_1.0-0             Rtsne_0.17            
    ##  [31] purrr_1.2.2            R.utils_2.13.0         ggrepel_0.9.8         
    ##  [34] irlba_2.3.7            listenv_0.10.1         spatstat.utils_3.2-2  
    ##  [37] goftest_1.2-3          RSpectra_0.16-2        spatstat.random_3.4-5 
    ##  [40] fitdistrplus_1.2-6     parallelly_1.47.0      codetools_0.2-20      
    ##  [43] DelayedArray_0.38.1    tidyselect_1.2.1       farver_2.1.2          
    ##  [46] lme4_2.0-1             spatstat.explore_3.8-0 jsonlite_2.0.0        
    ##  [49] e1071_1.7-17           progressr_0.19.0       ggridges_0.5.7        
    ##  [52] survival_3.8-6         iterators_1.0.14       tools_4.6.0           
    ##  [55] sna_2.8                ica_1.0-3              Rcpp_1.1.1-1.1        
    ##  [58] glue_1.8.1             SparseArray_1.12.2     xfun_0.57             
    ##  [61] withr_3.0.2            BiocManager_1.30.27    fastmap_1.2.0         
    ##  [64] boot_1.3-32            digest_0.6.39          rsvd_1.0.5            
    ##  [67] mime_0.13              scattermore_1.2        tensor_1.5.1          
    ##  [70] dichromat_2.0-0.1      spatstat.data_3.1-9    R.methodsS3_1.8.2     
    ##  [73] tidyr_1.3.2            data.table_1.18.4      class_7.3-23          
    ##  [76] httr_1.4.8             htmlwidgets_1.6.4      S4Arrays_1.12.0       
    ##  [79] uwot_0.2.4             pkgconfig_2.0.3        Exact_3.3             
    ##  [82] gtable_0.3.6           lmtest_0.9-40          S7_0.2.2              
    ##  [85] XVector_0.52.0         htmltools_0.5.9        dotCall64_1.2         
    ##  [88] scales_1.4.0           lmom_3.3               png_0.1-9             
    ##  [91] spatstat.univar_3.1-7  reformulas_0.4.4       knitr_1.51            
    ##  [94] rstudioapi_0.18.0      tzdb_0.5.0             coda_0.19-4.1         
    ##  [97] statnet.common_4.13.0  nlme_3.1-169           nloptr_2.2.1          
    ## [100] proxy_0.4-29           zoo_1.8-15             stringr_1.6.0         
    ## [103] rootSolve_1.8.2.4      KernSmooth_2.23-26     parallel_4.6.0        
    ## [106] miniUI_0.1.2           pillar_1.11.1          grid_4.6.0            
    ## [109] vctrs_0.7.3            RANN_2.6.2             promises_1.5.0        
    ## [112] xtable_1.8-8           cluster_2.1.8.2        evaluate_1.0.5        
    ## [115] readr_2.2.0            mvtnorm_1.3-7          cli_3.6.6             
    ## [118] compiler_4.6.0         rlang_1.2.0            future.apply_1.20.2   
    ## [121] labeling_0.4.3         fs_2.1.0               forcats_1.0.1         
    ## [124] plyr_1.8.9             stringi_1.8.7          network_1.20.0        
    ## [127] deldir_2.0-4           assertthat_0.2.1       lazyeval_0.2.3        
    ## [130] spatstat.geom_3.7-3    Matrix_1.7-5           RcppHNSW_0.6.0        
    ## [133] hms_1.1.4              patchwork_1.3.2        bit64_4.8.0           
    ## [136] future_1.70.0          shiny_1.13.0           haven_2.5.5           
    ## [139] rbibutils_2.4.1        ROCR_1.0-12            bit_4.6.0             
    ## [142] readxl_1.4.5
