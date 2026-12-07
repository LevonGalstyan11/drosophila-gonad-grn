Gene Regulatory Network Analysis of *Drosophila* Escort Cells Along the
Anterior–Posterior Axis
================
Levon Galstyan
December 7, 2026

# Overview

This analysis builds dynamic gene regulatory networks (GRNs) for escort
cells in the adult *Drosophila* ovary. It starts from the escort cell
subset saved in the cell selection analysis
(`ovary_cell_type_selection.md`, saved as `escort_cells.rds`).

Escort cells do not differentiate from anterior to posterior cells.
Instead, their position along the anterior–posterior axis of the
germarium is used as the ordering. A trajectory is built from anterior
to posterior escort cells, and the resulting pseudotime represents
position rather than developmental time.

The steps are:

1.  Build a trajectory with Monocle 3 and order the cells from anterior
    to posterior.
2.  Find genes that change dynamically along this ordering with epoch.
3.  Reconstruct a GRN between transcription factors (TFs) and dynamic
    genes.
4.  Split the ordering into epochs and extract the network active in
    each epoch.
5.  Rank the most influential TFs and plot the networks.

## Method

Gene regulatory network analysis was performed with epoch. First, genes
whose expression changes significantly along pseudotime (dynamically
expressed genes) are identified by fitting a generalized additive model
for each gene, and genes with constant expression are excluded.

Next, an initial network is inferred with a context likelihood of
relatedness (CLR)-like approach. The strength of the Pearson correlation
is computed between all pairs of dynamically expressed genes, and for
each gene, the distribution of its correlations with all other genes is
used as its background. Each transcription factor and target gene
correlation is then compared separately with the background distribution
of the transcription factor and with that of the target gene, giving two
z-scores, which are combined into a single score. Links whose combined
score is above 3 are kept. The cutoff applies to the combined value
rather than to each z-score separately, so a link can pass when one
z-score is high on its own or when both are moderately high. Judging
each correlation against the background of the genes involved reduces
false links from genes that correlate broadly with many others.

These links are then refined by cross-weighting. For each transcription
factor and target pair, the cross-correlation of their expression is
computed across a range of time lags along pseudotime, and the lag with
the highest correlation is taken as the offset between them. Links whose
timing does not fit direct regulation, such as a long delay between
transcription factor and target expression, are down-weighted. This
reduces false positives caused by indirect or implausible interactions.

Pseudotime is then divided into consecutive stages (epochs), and the
network is split into the links active within and between each epoch.
Finally, the importance of each transcription factor in each epoch
network is ranked using PageRank, betweenness and degree.

For escort cells, pseudotime and epochs describe consecutive positions
from anterior to posterior rather than stages of differentiation.

# Libraries

``` r
library(Seurat)
library(SeuratWrappers)  # as.cell_data_set()
library(monocle3)        # trajectory and pseudotime
library(epoch)           # dynamic GRN reconstruction
library(dplyr)           # left_join()
library(ggplot2)         # plot themes
```

# Input files

``` r
escort_file  <- "escort_cells.rds"                                   # from the cell selection analysis
tf_file      <- "~/Downloads/GSE131971/Trasncription_factors.txt"    # list of Drosophila TFs (FlyBase IDs)
gene_id_file <- "/Users/vandorenlab/biomart_geneid_gene_name.txt"    # FlyBase ID to gene name table
```

# Load the escort cell subset

``` r
escort_cells <- readRDS(escort_file)
escort_cells
```

    ## An object of class Seurat 
    ## 26357 features across 283 samples within 3 assays 
    ## Active assay: SCT (9424 features, 0 variable features)
    ##  3 layers present: counts, data, scale.data
    ##  2 other assays present: RNA, integrated
    ##  2 dimensional reductions calculated: pca, umap

``` r
DefaultAssay(escort_cells) <- "SCT"
DimPlot(escort_cells, label = TRUE)
```

![](Epoch_grn_escort_cells_files/figure-gfm/load-data-1.png)<!-- -->

## Positional markers

These markers are used to place the start of the ordering at the
anterior escort cells and its end at the posterior escort cells.

``` r
# Anterior escort cell markers
FeaturePlot(escort_cells, c("NetA", "Notum"))
```

![](Epoch_grn_escort_cells_files/figure-gfm/markers-anterior-1.png)<!-- -->

``` r
# Central escort cell markers
FeaturePlot(escort_cells, c("fax", "CG31431", "CG10073", "laza", "Wnt6", "Wnt4", "wun2",
                            "hh", "ptc", "dpr17", "GstE2", "Cys", "Irc"))
```

![](Epoch_grn_escort_cells_files/figure-gfm/markers-central-1.png)<!-- -->

``` r
# Posterior escort cell markers
FeaturePlot(escort_cells, c("wun2", "AdamTS-A", "santa-maria", "so", "CG12398"))
```

![](Epoch_grn_escort_cells_files/figure-gfm/markers-posterior-1.png)<!-- -->

# Trajectory with Monocle 3

## Convert to a Monocle object

The Seurat object is converted to a Monocle `cell_data_set`. The
clusters and UMAP from Seurat are carried over, and all cells are put in
a single partition so that Monocle builds one connected trajectory.

``` r
monocle_object <- as.cell_data_set(escort_cells)
fData(monocle_object)$gene_short <- rownames(fData(monocle_object))

# all cells in one partition
recreate.partition <- rep(1, length(monocle_object@colData@rownames))
names(recreate.partition) <- monocle_object@colData@rownames
recreate.partition <- as.factor(recreate.partition)
monocle_object@clusters$UMAP$partitions <- recreate.partition

# Seurat clusters
list_cluster <- escort_cells@active.ident
monocle_object@clusters$UMAP$clusters <- list_cluster

# Seurat UMAP coordinates
monocle_object@int_colData@listData$reducedDims$UMAP <- escort_cells@reductions$umap@cell.embeddings
```

``` r
plot_cells(monocle_object, color_cells_by = "cluster",
           label_groups_by_cluster = FALSE, group_label_size = 5) +
  theme(legend.position = "right")
```

![](Epoch_grn_escort_cells_files/figure-gfm/monocle-clusters-1.png)<!-- -->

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

![](Epoch_grn_escort_cells_files/figure-gfm/learn-graph-1.png)<!-- -->

## Order the cells from anterior to posterior

The ordering runs from top to bottom on the UMAP. It starts at the
anterior escort cells at the top end, where the anterior markers are
expressed. The root is set at the highest tip of the trajectory, chosen
in code rather than by clicking so that the choice is reproducible.

``` r
# tips (ends) of the trajectory
g      <- principal_graph(monocle_object)[["UMAP"]]
leaves <- names(which(igraph::degree(g) == 1))

# UMAP position of each tip
coords <- t(monocle_object@principal_graph_aux[["UMAP"]]$dp_mst)
coords[leaves, ]
```

    ##       umap_1    umap_2
    ## Y_3 8.450042 -5.279752
    ## Y_9 8.980290 -2.984600

``` r
# root = the highest tip on the UMAP (largest UMAP 2)
root_node <- leaves[which.max(coords[leaves, 2])]
root_node
```

    ## [1] "Y_9"

``` r
monocle_object <- order_cells(monocle_object, root_pr_nodes = root_node)
```

``` r
plot_cells(monocle_object, color_cells_by = "pseudotime",
           label_roots = TRUE, label_leaves = TRUE, label_branch_points = TRUE) +
  labs(title = "Escort cell ordering from anterior to posterior")
```

![](Epoch_grn_escort_cells_files/figure-gfm/pseudotime-plots-1.png)<!-- -->

``` r
plot_cells(monocle_object, color_cells_by = "cluster",
           label_groups_by_cluster = TRUE, group_label_size = 8)
```

![](Epoch_grn_escort_cells_files/figure-gfm/pseudotime-plots-2.png)<!-- -->

## Pseudotime table

``` r
monocle_object$monocle3_pseudotime <- pseudotime(monocle_object)
data.pseudo <- as.data.frame(colData(monocle_object))

head(data.pseudo)
```

    ##                            orig.ident nCount_RNA nFeature_RNA mitoPercent
    ## sample1_AGTGTCAGTTCGGCAC-1   sample_1      19116         3407    3.483992
    ## sample1_ATCCACCGTGTGGTTT-1   sample_1      30438         3983    2.388462
    ## sample1_CCTTTCTAGCGTCAAG-1   sample_1      20903         3547    3.387074
    ## sample1_CGAATGTCAGATGGGT-1   sample_1      15736         3609    2.935943
    ## sample1_CGCCAAGAGACAGGCT-1   sample_1      22892         3468    2.607898
    ## sample1_TCGTACCTCAACGGCC-1   sample_1      17080         3330    3.085480
    ##                            scDblFinder.class scDblFinder.score nCount_SCT
    ## sample1_AGTGTCAGTTCGGCAC-1           singlet       0.048592538      32786
    ## sample1_ATCCACCGTGTGGTTT-1           singlet       0.014469194      33194
    ## sample1_CCTTTCTAGCGTCAAG-1           singlet       0.032402176      32705
    ## sample1_CGAATGTCAGATGGGT-1           singlet       0.058448374      30387
    ## sample1_CGCCAAGAGACAGGCT-1           singlet       0.009106285      32841
    ## sample1_TCGTACCTCAACGGCC-1           singlet       0.044266451      32016
    ##                            nFeature_SCT integrated_snn_res.1.8 seurat_clusters
    ## sample1_AGTGTCAGTTCGGCAC-1         3420                     19              19
    ## sample1_ATCCACCGTGTGGTTT-1         3959                     19              19
    ## sample1_CCTTTCTAGCGTCAAG-1         3550                     19              19
    ## sample1_CGAATGTCAGATGGGT-1         3690                     19              19
    ## sample1_CGCCAAGAGACAGGCT-1         3461                     19              19
    ## sample1_TCGTACCTCAACGGCC-1         3379                     19              19
    ##                            ident Size_Factor monocle3_pseudotime
    ## sample1_AGTGTCAGTTCGGCAC-1    19       32786          2.09229667
    ## sample1_ATCCACCGTGTGGTTT-1    19       33194          1.92836026
    ## sample1_CCTTTCTAGCGTCAAG-1    19       32705          2.10728219
    ## sample1_CGAATGTCAGATGGGT-1    19       30387          0.02510703
    ## sample1_CGCCAAGAGACAGGCT-1    19       32841          2.18879729
    ## sample1_TCGTACCTCAACGGCC-1    19       32016          1.61182479

``` r
summary(data.pseudo$monocle3_pseudotime)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.0000  0.1933  0.7450  0.9015  1.5107  2.4973

# Gene regulatory network with epoch

## Expression data

SCTransform-normalized expression, with cells in the same order as the
pseudotime table.

``` r
sampTab <- data.pseudo

expDat <- GetAssayData(escort_cells, assay = "SCT", layer = "data")
expDat <- expDat[, rownames(sampTab)]

all(rownames(sampTab) == colnames(expDat))  # cells match
```

    ## [1] TRUE

``` r
dim(expDat)
```

    ## [1] 9424  283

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

Genes whose expression changes along the anterior–posterior ordering (p
\< 0.05).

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

    ## [1] 2782

## Static GRN reconstruction

``` r
expDat_mat <- as.matrix(expDat)

grnDF <- reconstructGRN(expDat_mat, dmTFs, dgenes, method = "pearson", zThresh = 3)
grnDF <- crossweight(grnDF, expDat_mat, xdyn, filter_thresh = 0)

head(grnDF, 10)
```

    ##         TG      TF   zscore      corr     offset weighted_score
    ## 1     Parp  Eip93F 3.424005 0.2186787 -4.5000000       3.424005
    ## 2     Parp    mamo 9.078569 0.3255577 -0.6315789       9.078569
    ## 3     Parp    zfh1 3.208836 0.2117180 -5.6842105       3.208836
    ## 4  CG12581     cas 5.891850 0.3056162 13.8947368       1.076220
    ## 5  CG12581  CG6654 3.057679 0.2004562  5.6315789       3.057679
    ## 6  CG12581 CG14441 4.692981 0.2744527  2.4210526       4.692981
    ## 7  CG12581     ttk 3.079029 0.2235413  4.3947368       3.079029
    ## 8      Gel  CG1647 3.841680 0.2282123  1.6315789       3.841680
    ## 9      Gel      ci 3.937136 0.2477139  1.6052632       3.937136
    ## 10     Gel    D19A 3.892133 0.2278582  1.3157895       3.892133

### Static network

The full TF network before it is split into epochs.

``` r
set.seed(123)
plot_dynamic_network(list(static_network = grnDF), dmTFs, only_TFs = TRUE)
```

![](Epoch_grn_escort_cells_files/figure-gfm/static-network-1.png)<!-- -->

## Dynamic network extraction

The ordering is split into 8 epochs, genes are assigned to the epochs
where they are active, and the static network is split into the links
active within and between epochs.

``` r
xdyn$genes <- xdyn$genes[!is.na(xdyn$genes)]

xdyn <- define_epochs(xdyn, expDat_mat, method = "pseudotime", num_epochs = 8)
epoch_assignments <- assign_epochs(expDat_mat, dynRes = xdyn)
```

    ## There are  958  orphan genes

``` r
dynamic_grn <- epochGRN(grnDF, epoch_assignments)
```

    ##      from     to           name
    ## 1  epoch1 epoch2 epoch1..epoch2
    ## 2  epoch2 epoch3 epoch2..epoch3
    ## 3  epoch3 epoch4 epoch3..epoch4
    ## 4  epoch4 epoch5 epoch4..epoch5
    ## 5  epoch5 epoch6 epoch5..epoch6
    ## 6  epoch6 epoch7 epoch6..epoch7
    ## 7  epoch7 epoch8 epoch7..epoch8
    ## 8  epoch1 epoch1 epoch1..epoch1
    ## 9  epoch2 epoch2 epoch2..epoch2
    ## 10 epoch3 epoch3 epoch3..epoch3
    ## 11 epoch4 epoch4 epoch4..epoch4
    ## 12 epoch5 epoch5 epoch5..epoch5
    ## 13 epoch6 epoch6 epoch6..epoch6
    ## 14 epoch7 epoch7 epoch7..epoch7
    ## 15 epoch8 epoch8 epoch8..epoch8

``` r
names(dynamic_grn)
```

    ##  [1] "epoch1..epoch2" "epoch2..epoch3" "epoch3..epoch4" "epoch4..epoch5"
    ##  [5] "epoch5..epoch6" "epoch6..epoch7" "epoch7..epoch8" "epoch1..epoch1"
    ##  [9] "epoch2..epoch2" "epoch3..epoch3" "epoch4..epoch4" "epoch5..epoch5"
    ## [13] "epoch6..epoch6" "epoch7..epoch7" "epoch8..epoch8"

## Dynamic TFs along the ordering

Smoothed expression of the dynamically expressed TFs from anterior to
posterior. This also helps to check the epoch assignments.

``` r
ccells <- xdyn$cells
expSmoothed <- grnKsmooth(expDat, ccells, BW = 0.03)

tfstoplot <- intersect(dgenes, dmTFs)
dynTFs <- xdyn
dynTFs$genes <- dynTFs$genes[names(dynTFs$genes) %in% tfstoplot]

hm_dyn(expSmoothed, dynTFs, topX = 80)
```

![](Epoch_grn_escort_cells_files/figure-gfm/tf-heatmap-1.png)<!-- -->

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

    ##              TG     TF   zscore       corr    offset weighted_score interaction
    ## 258      CG1024  maf-S 3.773364  0.1614037  5.131579       3.773364  activation
    ## 259      CG1024    Myc 4.267684 -0.1691263  3.105263       4.267684  repression
    ## 260      CG1024   Pdp1 3.668293  0.1595579  1.631579       3.668293  activation
    ## 347        MAGE    zld 3.133830  0.1973710  1.184211       3.133830  activation
    ## 352 alpha-Est10 chinmo 8.730210  0.2295025  6.000000       8.730210  activation
    ## 353 alpha-Est10    cic 3.371232  0.1936706 -3.605263       3.371232  activation

``` r
community_assignments <- find_communities(dynamic_grn)
head(community_assignments$epoch3..epoch3)
```

    ##      gene communities
    ## 1    Parp           1
    ## 2 CG12581           2
    ## 3 CG14642           1
    ## 4  CG9776           1
    ## 5    Skp2           1
    ## 6    Cont           1

## Network plots per epoch

TF-only networks for each epoch. Nodes are coloured by community and
faded by betweenness.

``` r
set.seed(123)
plot_dynnet_detail(dynamic_grn, tfs = dmTFs, only_TFs = TRUE, order = c("epoch1..epoch1"), communities = NULL, compute_betweenness = TRUE)
```

![](Epoch_grn_escort_cells_files/figure-gfm/network-plots-1.png)<!-- -->

``` r
plot_dynnet_detail(dynamic_grn, tfs = dmTFs, only_TFs = TRUE, order = c("epoch2..epoch2"), communities = NULL, compute_betweenness = TRUE)
```

![](Epoch_grn_escort_cells_files/figure-gfm/network-plots-2.png)<!-- -->

``` r
plot_dynnet_detail(dynamic_grn, tfs = dmTFs, only_TFs = TRUE, order = c("epoch3..epoch3"), communities = NULL, compute_betweenness = TRUE)
```

![](Epoch_grn_escort_cells_files/figure-gfm/network-plots-3.png)<!-- -->

``` r
plot_dynnet_detail(dynamic_grn, tfs = dmTFs, only_TFs = TRUE, order = c("epoch4..epoch4"), communities = NULL, compute_betweenness = TRUE)
```

![](Epoch_grn_escort_cells_files/figure-gfm/network-plots-4.png)<!-- -->

``` r
plot_dynnet_detail(dynamic_grn, tfs = dmTFs, only_TFs = TRUE, order = c("epoch5..epoch5"), communities = NULL, compute_betweenness = TRUE)
```

![](Epoch_grn_escort_cells_files/figure-gfm/network-plots-5.png)<!-- -->

``` r
plot_dynnet_detail(dynamic_grn, tfs = dmTFs, only_TFs = TRUE, order = c("epoch6..epoch6"), communities = NULL, compute_betweenness = TRUE)
```

![](Epoch_grn_escort_cells_files/figure-gfm/network-plots-6.png)<!-- -->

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
