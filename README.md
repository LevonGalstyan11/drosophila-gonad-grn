## Gene regulatory network analysis of Drosophila ovary cell types

This repository contains a single-cell RNA-seq analysis of the adult Drosophila ovary. Germline, escort, and follicle cells are isolated from a published single-cell atlas, and dynamic gene regulatory networks (GRNs) are then reconstructed along their differentiation trajectories.

A GRN links transcription factors to the genes they are predicted to regulate. A dynamic GRN shows how these links change as cells differentiate. Cells are ordered along a developmental trajectory (pseudotime), the trajectory is divided into consecutive stages (epochs), and a separate network is inferred for each stage.

### Analyses
Each analysis is an R Markdown file (.Rmd) with a rendered report (.md) that shows the code, output and figures.


**1. Cell type isolation:** quality control, doublet removal, SCTransform normalization and integration of three samples, followed by clustering and isolation of germline, escort, and follicle cells.\
**2. Gene regulatory networks:** trajectory and pseudotime of different lineages is constructed with Monocle 3, followed by dynamic GRN reconstruction, epoch-specific networks and TF ranking with epoch.


### Data
Three adult ovary datasets from GEO series GSE136162 (GSM4615209, GSM4615210, GSM4615211), published in:\
Rust, K., Byrnes, L.E., Yu, K.S. et al. A single-cell atlas and lineage analysis of the adult Drosophila ovary. Nat Commun 11, 5628 (2020). https://doi.org/10.1038/s41467-020-19361-0 \

The raw data and intermediate .rds objects are not included in this repository. To reproduce the analysis, download the processed count matrices from GEO and place each sample in its own folder (sample_1/, sample_2/, sample_3/) containing barcodes.tsv.gz, features.tsv.gz and matrix.mtx.gz.

### Requirements
R with the following packages:\
Cell type isolation: Seurat, scuttle, scDblFinder, glmGamPoi\
Regulatory networks: Seurat, SeuratWrappers, monocle3, epoch, dplyr, ggplot2\
Package versions are listed in the session info at the end of each report.

### Main tools
Seurat: normalization (SCTransform), integration and clustering\
scDblFinder: doublet detection\
Monocle 3: trajectory and pseudotime\
epoch: dynamic GRN reconstruction. Su EY, Spangler A, Bian Q, Kasamoto JY, Cahan P. Reconstruction of dynamic regulatory networks reveals signaling-induced topology changes associated with germ layer specification. Stem Cell Reports 17(2):427–442 (2022). https://doi.org/10.1016/j.stemcr.2021.12.018
