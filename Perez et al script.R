library(dplyr)
library(Seurat)
library(patchwork)
library(tidyverse)
library(ggplot2)
library(hdf5r)
library(DoubletFinder)
library(vioplot)
library(cowplot)
library(celda)
library(DropletUtils)
library(scater)
library(ggrepel)
library(pheatmap)

#Remove ambient RNAs with DecontX
CAMKII_CTRL_1.sce <- read10xCounts("My Box Notes/A/filtered_feature_bc_matrix/")
CAMKII_CTRL_1_raw.sce <- read10xCounts("My Box Notes/A/raw_feature_bc_matrix/")
CAMKII_CTRL_2.sce <- read10xCounts("My Box Notes/C/filtered_feature_bc_matrix/")
CAMKII_CTRL_2_raw.sce <- read10xCounts("My Box Notes/C/raw_feature_bc_matrix/")
CAMKII_APP_1.sce <- read10xCounts("My Box Notes/B/filtered_feature_bc_matrix/")
CAMKII_APP_1_raw.sce <- read10xCounts("My Box Notes/B/raw_feature_bc_matrix/")
CAMKII_APP_2.sce <- read10xCounts("My Box Notes/D/filtered_feature_bc_matrix/")
CAMKII_APP_2_raw.sce <- read10xCounts("My Box Notes/D/raw_feature_bc_matrix/")
VGLUT1_CTRL_1.sce <- read10xCounts("My Box Notes/S1/filtered_feature_bc_matrix/")
VGLUT1_CTRL_1_raw.sce <- read10xCounts("My Box Notes/S1/raw_feature_bc_matrix/")
VGLUT1_CTRL_2.sce <- read10xCounts("My Box Notes/S2/filtered_feature_bc_matrix/")
VGLUT1_CTRL_2_raw.sce <- read10xCounts("My Box Notes/S2/raw_feature_bc_matrix/")
VGLUT1_APP_1.sce <- read10xCounts("My Box Notes/S3/filtered_feature_bc_matrix/")
VGLUT1_APP_1_raw.sce <- read10xCounts("My Box Notes/S3/raw_feature_bc_matrix/")
VGLUT1_APP_2.sce <- read10xCounts("My Box Notes/S4/filtered_feature_bc_matrix/")
VGLUT1_APP_2_raw.sce <- read10xCounts("My Box Notes/S4/raw_feature_bc_matrix/")
GAD2_CTRL_1.sce <- read10xCounts("My Box Notes/E/filtered_feature_bc_matrix/")
GAD2_CTRL_1_raw.sce <- read10xCounts("My Box Notes/E/raw_feature_bc_matrix/")
GAD2_CTRL_2.sce <- read10xCounts("My Box Notes/G/filtered_feature_bc_matrix/")
GAD2_CTRL_2_raw.sce <- read10xCounts("My Box Notes/G/raw_feature_bc_matrix/")
GAD2_APP_1.sce <- read10xCounts("My Box Notes/F/filtered_feature_bc_matrix/")
GAD2_APP_1_raw.sce <- read10xCounts("My Box Notes/F/raw_feature_bc_matrix/")
GAD2_APP_2.sce <- read10xCounts("My Box Notes/H/filtered_feature_bc_matrix/")
GAD2_APP_2_raw.sce <- read10xCounts("My Box Notes/H/raw_feature_bc_matrix/")

CAMKII_CTRL_1.decontX <- decontX(x = CAMKII_CTRL_1.sce, background = CAMKII_CTRL_1_raw.sce)
CAMKII_CTRL_2.decontX <- decontX(x = CAMKII_CTRL_2.sce, background = CAMKII_CTRL_2_raw.sce)
CAMKII_APP_1.decontX <- decontX(x = CAMKII_APP_1.sce, background = CAMKII_APP_1_raw.sce)
CAMKII_APP_2.decontX <- decontX(x = CAMKII_APP_2.sce, background = CAMKII_APP_2_raw.sce)
VGLUT1_CTRL_1.decontX <- decontX(x = VGLUT1_CTRL_1.sce, background = VGLUT1_CTRL_1_raw.sce)
VGLUT1_CTRL_2.decontX <- decontX(x = VGLUT1_CTRL_2.sce, background = VGLUT1_CTRL_2_raw.sce)
VGLUT1_APP_1.decontX <- decontX(x = VGLUT1_APP_1.sce, background = VGLUT1_APP_1_raw.sce)
VGLUT1_APP_2.decontX <- decontX(x = VGLUT1_APP_2.sce, background = VGLUT1_APP_2_raw.sce)
GAD2_CTRL_1.decontX <- decontX(x = GAD2_CTRL_1.sce, background = GAD2_CTRL_1_raw.sce)
GAD2_CTRL_2.decontX <- decontX(x = GAD2_CTRL_2.sce, background = GAD2_CTRL_2_raw.sce)
GAD2_APP_1.decontX <- decontX(x = GAD2_APP_1.sce, background = GAD2_APP_1_raw.sce)
GAD2_APP_2.decontX <- decontX(x = GAD2_APP_2.sce, background = GAD2_APP_2_raw.sce)

CAMKII_CTRL_1.umap <- reducedDim(CAMKII_CTRL_1.decontX, "decontX_UMAP")
CAMKII_CTRL_2.umap <- reducedDim(CAMKII_CTRL_2.decontX, "decontX_UMAP")
CAMKII_APP_1.umap <- reducedDim(CAMKII_APP_1.decontX, "decontX_UMAP")
CAMKII_APP_2.umap <- reducedDim(CAMKII_APP_2.decontX, "decontX_UMAP")
VGLUT1_CTRL_1.umap <- reducedDim(VGLUT1_CTRL_1.decontX, "decontX_UMAP")
VGLUT1_CTRL_2.umap <- reducedDim(VGLUT1_CTRL_2.decontX, "decontX_UMAP")
VGLUT1_APP_1.umap <- reducedDim(VGLUT1_APP_1.decontX, "decontX_UMAP")
VGLUT1_APP_2.umap <- reducedDim(VGLUT1_APP_2.decontX, "decontX_UMAP")
GAD2_CTRL_1.umap <- reducedDim(GAD2_CTRL_1.decontX, "decontX_UMAP")
GAD2_CTRL_2.umap <- reducedDim(GAD2_CTRL_2.decontX, "decontX_UMAP")
GAD2_APP_1.umap <- reducedDim(GAD2_APP_1.decontX, "decontX_UMAP")
GAD2_APP_2.umap <- reducedDim(GAD2_APP_2.decontX, "decontX_UMAP")

plotDimReduceCluster(x = CAMKII_CTRL_1.decontX$decontX_clusters, dim1 = umap[, 1], dim2 = umap[, 2]) +
  plotDecontXContamination(CAMKII_CTRL_1.decontX)
plotDimReduceCluster(x = CAMKII_CTRL_2.decontX$decontX_clusters, dim1 = umap[, 1], dim2 = umap[, 2]) +
  plotDecontXContamination(CAMKII_CTRL_2.decontX)
plotDimReduceCluster(x = CAMKII_APP_1.decontX$decontX_clusters, dim1 = umap[, 1], dim2 = umap[, 2]) +
  plotDecontXContamination(CAMKII_APP_1.decontX)
plotDimReduceCluster(x = CAMKII_APP_2.decontX$decontX_clusters, dim1 = umap[, 1], dim2 = umap[, 2]) +
  plotDecontXContamination(CAMKII_APP_2.decontX)
plotDimReduceCluster(x = VGLUT1_CTRL_1.decontX$decontX_clusters, dim1 = umap[, 1], dim2 = umap[, 2]) +
  plotDecontXContamination(VGLUT1_CTRL_1.decontX)
plotDimReduceCluster(x = VGLUT1_CTRL_2.decontX$decontX_clusters, dim1 = umap[, 1], dim2 = umap[, 2]) +
  plotDecontXContamination(VGLUT1_CTRL_2.decontX)
plotDimReduceCluster(x = VGLUT1_APP_1.decontX$decontX_clusters, dim1 = umap[, 1], dim2 = umap[, 2]) +
  plotDecontXContamination(VGLUT1_APP_1.decontX)
plotDimReduceCluster(x = VGLUT1_APP_2.decontX$decontX_clusters, dim1 = umap[, 1], dim2 = umap[, 2]) +
  plotDecontXContamination(VGLUT1_APP_2.decontX)
plotDimReduceCluster(x = GAD2_CTRL_1.decontX$decontX_clusters, dim1 = umap[, 1], dim2 = umap[, 2]) +
  plotDecontXContamination(GAD2_CTRL_1.decontX)
plotDimReduceCluster(x = GAD2_CTRL_2.decontX$decontX_clusters, dim1 = umap[, 1], dim2 = umap[, 2]) +
  plotDecontXContamination(GAD2_CTRL_2.decontX)
plotDimReduceCluster(x = GAD2_APP_1.decontX$decontX_clusters, dim1 = umap[, 1], dim2 = umap[, 2]) +
  plotDecontXContamination(GAD2_APP_1.decontX)
plotDimReduceCluster(x = GAD2_APP_2.decontX$decontX_clusters, dim1 = umap[, 1], dim2 = umap[, 2]) +
  plotDecontXContamination(GAD2_APP_2.decontX)

CAMKII_CTRL_1.decontX$decontX_clusters
CAMKII_CTRL_2.decontX$decontX_clusters
CAMKII_APP_1.decontX$decontX_clusters
CAMKII_APP_2.decontX$decontX_clusters
VGLUT1_CTRL_1.decontX$decontX_clusters
VGLUT1_CTRL_2.decontX$decontX_clusters
VGLUT1_APP_1.decontX$decontX_clusters
VGLUT1_APP_2.decontX$decontX_clusters
GAD2_CTRL_1.decontX$decontX_clusters
GAD2_CTRL_2.decontX$decontX_clusters
GAD2_APP_1.decontX$decontX_clusters
GAD2_APP_2.decontX$decontX_clusters

DropletUtils:::write10xCounts("My Box Notes/CAMKII_CTRL_1_decontX_outs", round(decontXcounts(CAMKII_CTRL_1.decontX)),
                              gene.symbol = rowData(CAMKII_CTRL_1.sce)$Symbol,
                              barcodes = colData(CAMKII_CTRL_1.sce)$Barcode)

DropletUtils:::write10xCounts("My Box Notes/CAMKII_CTRL_2_decontX_outs", round(decontXcounts(CAMKII_CTRL_2.decontX)),
                              gene.symbol = rowData(CAMKII_CTRL_2.sce)$Symbol,
                              barcodes = colData(CAMKII_CTRL_2.sce)$Barcode)

DropletUtils:::write10xCounts("My Box Notes/CAMKII_APP_1_decontX_outs", round(decontXcounts(CAMKII_APP_1.decontX)),
                              gene.symbol = rowData(CAMKII_APP_1.sce)$Symbol,
                              barcodes = colData(CAMKII_APP_1.sce)$Barcode)

DropletUtils:::write10xCounts("My Box Notes/CAMKII_APP_2_decontX_outs", round(decontXcounts(CAMKII_APP_2.decontX)),
                              gene.symbol = rowData(CAMKII_APP_2.sce)$Symbol,
                              barcodes = colData(CAMKII_APP_2.sce)$Barcode)

DropletUtils:::write10xCounts("My Box Notes/VGLUT1_CTRL_1_decontX_outs", round(decontXcounts(VGLUT1_CTRL_1.decontX)),
                              gene.symbol = rowData(VGLUT1_CTRL_1.sce)$Symbol,
                              barcodes = colData(VGLUT1_CTRL_1.sce)$Barcode)

DropletUtils:::write10xCounts("My Box Notes/VGLUT1_CTRL_2_decontX_outs", round(decontXcounts(VGLUT1_CTRL_2.decontX)),
                              gene.symbol = rowData(VGLUT1_CTRL_2.sce)$Symbol,
                              barcodes = colData(VGLUT1_CTRL_2.sce)$Barcode)

DropletUtils:::write10xCounts("My Box Notes/VGLUT1_APP_1_decontX_outs", round(decontXcounts(VGLUT1_APP_1.decontX)),
                              gene.symbol = rowData(VGLUT1_APP_1.sce)$Symbol,
                              barcodes = colData(VGLUT1_APP_1.sce)$Barcode)

DropletUtils:::write10xCounts("My Box Notes/VGLUT1_APP_2_decontX_outs", round(decontXcounts(VGLUT1_APP_2.decontX)),
                              gene.symbol = rowData(VGLUT1_APP_2.sce)$Symbol,
                              barcodes = colData(VGLUT1_APP_2.sce)$Barcode)

DropletUtils:::write10xCounts("My Box Notes/GAD2_CTRL_1_decontX_outs", round(decontXcounts(GAD2_CTRL_1.decontX)),
                              gene.symbol = rowData(GAD2_CTRL_1.sce)$Symbol,
                              barcodes = colData(GAD2_CTRL_1.sce)$Barcode)

DropletUtils:::write10xCounts("My Box Notes/GAD2_CTRL_2_decontX_outs", round(decontXcounts(GAD2_CTRL_2.decontX)),
                              gene.symbol = rowData(GAD2_CTRL_2.sce)$Symbol,
                              barcodes = colData(GAD2_CTRL_2.sce)$Barcode)

DropletUtils:::write10xCounts("My Box Notes/GAD2_APP_1_decontX_outs", round(decontXcounts(GAD2_APP_1.decontX)),
                              gene.symbol = rowData(GAD2_APP_1.sce)$Symbol,
                              barcodes = colData(GAD2_APP_1.sce)$Barcode)

DropletUtils:::write10xCounts("My Box Notes/GAD2_APP_2_decontX_outs", round(decontXcounts(GAD2_APP_2.decontX)),
                              gene.symbol = rowData(GAD2_APP_2.sce)$Symbol,
                              barcodes = colData(GAD2_APP_2.sce)$Barcode)

#Read aligned data
CAMKII_CTRL_1.data <- Read10X(data.dir = "My Box Notes/CAMKII_CTRL_1_decontX_outs/")
CAMKII_CTRL_2.data <- Read10X(data.dir = "My Box Notes/CAMKII_CTRL_2_decontX_outs/")

CAMKII_APP_1.data <- Read10X(data.dir = "My Box Notes/CAMKII_APP_1_decontX_outs/")
CAMKII_APP_2.data <- Read10X(data.dir = "My Box Notes/CAMKII_APP_2_decontX_outs/")

VGLUT1_CTRL_1.data <- Read10X(data.dir = "My Box Notes/VGLUT1_CTRL_1_decontX_outs/")
VGLUT1_CTRL_2.data <- Read10X(data.dir = "My Box Notes/VGLUT1_CTRL_2_decontX_outs/")

VGLUT1_APP_1.data <- Read10X(data.dir = "My Box Notes/VGLUT1_APP_1_decontX_outs/")
VGLUT1_APP_2.data <- Read10X(data.dir = "My Box Notes/VGLUT1_APP_2_decontX_outs/")

GAD2_CTRL_1.data <- Read10X(data.dir = "My Box Notes/GAD2_CTRL_1_decontX_outs/")
GAD2_CTRL_2.data <- Read10X(data.dir = "My Box Notes/GAD2_CTRL_2_decontX_outs/")

GAD2_APP_1.data <- Read10X(data.dir = "My Box Notes/GAD2_APP_1_decontX_outs/")
GAD2_APP_2.data <- Read10X(data.dir = "My Box Notes/GAD2_APP_2_decontX_outs/")

#Create Seurat object
CAMKII_CTRL_1 <- CreateSeuratObject(counts = CAMKII_CTRL_1.data, project = "CAMKII_CTRL_1", min.cells = 3, min.features = 200)
CAMKII_CTRL_2 <- CreateSeuratObject(counts = CAMKII_CTRL_2.data, project = "CAMKII_CTRL_2", min.cells = 3, min.features = 200)

CAMKII_APP_1 <- CreateSeuratObject(counts = CAMKII_APP_1.data, project = "CAMKII_APP_1", min.cells = 3, min.features = 200)
CAMKII_APP_2 <- CreateSeuratObject(counts = CAMKII_APP_2.data, project = "CAMKII_APP_2", min.cells = 3, min.features = 200)

VGLUT1_CTRL_1 <- CreateSeuratObject(counts = VGLUT1_CTRL_1.data, project = "VGLUT1_CTRL_1", min.cells = 3, min.features = 200)
VGLUT1_CTRL_2 <- CreateSeuratObject(counts = VGLUT1_CTRL_2.data, project = "VGLUT1_CTRL_2", min.cells = 3, min.features = 200)

VGLUT1_APP_1 <- CreateSeuratObject(counts = VGLUT1_APP_1.data, project = "VGLUT1_APP_1", min.cells = 3, min.features = 200)
VGLUT1_APP_2 <- CreateSeuratObject(counts = VGLUT1_APP_2.data, project = "VGLUT1_APP_2", min.cells = 3, min.features = 200)

GAD2_CTRL_1 <- CreateSeuratObject(counts = GAD2_CTRL_1.data, project = "GAD2_CTRL_1", min.cells = 3, min.features = 200)
GAD2_CTRL_2 <- CreateSeuratObject(counts = GAD2_CTRL_2.data, project = "GAD2_CTRL_2", min.cells = 3, min.features = 200)

GAD2_APP_1 <- CreateSeuratObject(counts = GAD2_APP_1.data, project = "GAD2_APP_1", min.cells = 3, min.features = 200)
GAD2_APP_2 <- CreateSeuratObject(counts = GAD2_APP_2.data, project = "GAD2_APP_2", min.cells = 3, min.features = 200)

#Add percentages of mitochondrial and ribosomal RNA
CAMKII_CTRL_1[["percent.mt"]] <- PercentageFeatureSet(CAMKII_CTRL_1, pattern = "^mt-")
CAMKII_CTRL_1[["percent.rps"]] <- PercentageFeatureSet(CAMKII_CTRL_1, pattern = "^Rps")
CAMKII_CTRL_1[["percent.rpl"]] <- PercentageFeatureSet(CAMKII_CTRL_1, pattern = "^Rpl")

CAMKII_CTRL_2[["percent.mt"]] <- PercentageFeatureSet(CAMKII_CTRL_2, pattern = "^mt-")
CAMKII_CTRL_2[["percent.rps"]] <- PercentageFeatureSet(CAMKII_CTRL_2, pattern = "^Rps")
CAMKII_CTRL_2[["percent.rpl"]] <- PercentageFeatureSet(CAMKII_CTRL_2, pattern = "^Rpl")

CAMKII_APP_1[["percent.mt"]] <- PercentageFeatureSet(CAMKII_APP_1, pattern = "^mt-")
CAMKII_APP_1[["percent.rps"]] <- PercentageFeatureSet(CAMKII_APP_1, pattern = "^Rps")
CAMKII_APP_1[["percent.rpl"]] <- PercentageFeatureSet(CAMKII_APP_1, pattern = "^Rpl")

CAMKII_APP_2[["percent.mt"]] <- PercentageFeatureSet(CAMKII_APP_2, pattern = "^mt-")
CAMKII_APP_2[["percent.rps"]] <- PercentageFeatureSet(CAMKII_APP_2, pattern = "^Rps")
CAMKII_APP_2[["percent.rpl"]] <- PercentageFeatureSet(CAMKII_APP_2, pattern = "^Rpl")

VGLUT1_CTRL_1[["percent.mt"]] <- PercentageFeatureSet(VGLUT1_CTRL_1, pattern = "^mt-")
VGLUT1_CTRL_1[["percent.rps"]] <- PercentageFeatureSet(VGLUT1_CTRL_1, pattern = "^Rps")
VGLUT1_CTRL_1[["percent.rpl"]] <- PercentageFeatureSet(VGLUT1_CTRL_1, pattern = "^Rpl")

VGLUT1_CTRL_2[["percent.mt"]] <- PercentageFeatureSet(VGLUT1_CTRL_2, pattern = "^mt-")
VGLUT1_CTRL_2[["percent.rps"]] <- PercentageFeatureSet(VGLUT1_CTRL_2, pattern = "^Rps")
VGLUT1_CTRL_2[["percent.rpl"]] <- PercentageFeatureSet(VGLUT1_CTRL_2, pattern = "^Rpl")

VGLUT1_APP_1[["percent.mt"]] <- PercentageFeatureSet(VGLUT1_APP_1, pattern = "^mt-")
VGLUT1_APP_1[["percent.rps"]] <- PercentageFeatureSet(VGLUT1_APP_1, pattern = "^Rps")
VGLUT1_APP_1[["percent.rpl"]] <- PercentageFeatureSet(VGLUT1_APP_1, pattern = "^Rpl")

VGLUT1_APP_2[["percent.mt"]] <- PercentageFeatureSet(VGLUT1_APP_2, pattern = "^mt-")
VGLUT1_APP_2[["percent.rps"]] <- PercentageFeatureSet(VGLUT1_APP_2, pattern = "^Rps")
VGLUT1_APP_2[["percent.rpl"]] <- PercentageFeatureSet(VGLUT1_APP_2, pattern = "^Rpl")

GAD2_CTRL_1[["percent.mt"]] <- PercentageFeatureSet(GAD2_CTRL_1, pattern = "^mt-")
GAD2_CTRL_1[["percent.rps"]] <- PercentageFeatureSet(GAD2_CTRL_1, pattern = "^Rps")
GAD2_CTRL_1[["percent.rpl"]] <- PercentageFeatureSet(GAD2_CTRL_1, pattern = "^Rpl")

GAD2_CTRL_2[["percent.mt"]] <- PercentageFeatureSet(GAD2_CTRL_2, pattern = "^mt-")
GAD2_CTRL_2[["percent.rps"]] <- PercentageFeatureSet(GAD2_CTRL_2, pattern = "^Rps")
GAD2_CTRL_2[["percent.rpl"]] <- PercentageFeatureSet(GAD2_CTRL_2, pattern = "^Rpl")

GAD2_APP_1[["percent.mt"]] <- PercentageFeatureSet(GAD2_APP_1, pattern = "^mt-")
GAD2_APP_1[["percent.rps"]] <- PercentageFeatureSet(GAD2_APP_1, pattern = "^Rps")
GAD2_APP_1[["percent.rpl"]] <- PercentageFeatureSet(GAD2_APP_1, pattern = "^Rpl")

GAD2_APP_2[["percent.mt"]] <- PercentageFeatureSet(GAD2_APP_2, pattern = "^mt-")
GAD2_APP_2[["percent.rps"]] <- PercentageFeatureSet(GAD2_APP_2, pattern = "^Rps")
GAD2_APP_2[["percent.rpl"]] <- PercentageFeatureSet(GAD2_APP_2, pattern = "^Rpl")

#Visualize QC data
VlnPlot(CAMKII_CTRL_1, features = c("nFeature_RNA"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_CTRL_1, features = c("nCount_RNA"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_CTRL_1, features = c("percent.mt"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_CTRL_1, features = c("percent.rps"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_CTRL_1, features = c("percent.rpl"), ncol = 1, pt.size = 0, col = "black")

VlnPlot(CAMKII_CTRL_2, features = c("nFeature_RNA"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_CTRL_2, features = c("nCount_RNA"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_CTRL_2, features = c("percent.mt"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_CTRL_2, features = c("percent.rps"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_CTRL_2, features = c("percent.rpl"), ncol = 1, pt.size = 0, col = "black")

VlnPlot(CAMKII_APP_1, features = c("nFeature_RNA"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_APP_1, features = c("nCount_RNA"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_APP_1, features = c("percent.mt"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_APP_1, features = c("percent.rps"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_APP_1, features = c("percent.rpl"), ncol = 1, pt.size = 0, col = "black")

VlnPlot(CAMKII_APP_2, features = c("nFeature_RNA"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_APP_2, features = c("nCount_RNA"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_APP_2, features = c("percent.mt"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_APP_2, features = c("percent.rps"), ncol = 1, pt.size = 0, col = "black")
VlnPlot(CAMKII_APP_2, features = c("percent.rpl"), ncol = 1, pt.size = 0, col = "black")

VlnPlot(VGLUT1_CTRL_1, features = c("nFeature_RNA"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_CTRL_1, features = c("nCount_RNA"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_CTRL_1, features = c("percent.mt"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_CTRL_1, features = c("percent.rps"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_CTRL_1, features = c("percent.rpl"), ncol = 1, pt.size = 0, col = "#ff9403")

VlnPlot(VGLUT1_CTRL_2, features = c("nFeature_RNA"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_CTRL_2, features = c("nCount_RNA"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_CTRL_2, features = c("percent.mt"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_CTRL_2, features = c("percent.rps"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_CTRL_2, features = c("percent.rpl"), ncol = 1, pt.size = 0, col = "#ff9403")

VlnPlot(VGLUT1_APP_1, features = c("nFeature_RNA"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_APP_1, features = c("nCount_RNA"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_APP_1, features = c("percent.mt"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_APP_1, features = c("percent.rps"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_APP_1, features = c("percent.rpl"), ncol = 1, pt.size = 0, col = "#ff9403")

VlnPlot(VGLUT1_APP_2, features = c("nFeature_RNA"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_APP_2, features = c("nCount_RNA"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_APP_2, features = c("percent.mt"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_APP_2, features = c("percent.rps"), ncol = 1, pt.size = 0, col = "#ff9403")
VlnPlot(VGLUT1_APP_2, features = c("percent.rpl"), ncol = 1, pt.size = 0, col = "#ff9403")

VlnPlot(GAD2_CTRL_1, features = c("nFeature_RNA"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_CTRL_1, features = c("nCount_RNA"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_CTRL_1, features = c("percent.mt"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_CTRL_1, features = c("percent.rps"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_CTRL_1, features = c("percent.rpl"), ncol = 1, pt.size = 0, col = "#0097ff")

VlnPlot(GAD2_CTRL_2, features = c("nFeature_RNA"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_CTRL_2, features = c("nCount_RNA"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_CTRL_2, features = c("percent.mt"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_CTRL_2, features = c("percent.rps"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_CTRL_2, features = c("percent.rpl"), ncol = 1, pt.size = 0, col = "#0097ff")

VlnPlot(GAD2_APP_1, features = c("nFeature_RNA"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_APP_1, features = c("nCount_RNA"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_APP_1, features = c("percent.mt"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_APP_1, features = c("percent.rps"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_APP_1, features = c("percent.rpl"), ncol = 1, pt.size = 0, col = "#0097ff")

VlnPlot(GAD2_APP_2, features = c("nFeature_RNA"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_APP_2, features = c("nCount_RNA"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_APP_2, features = c("percent.mt"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_APP_2, features = c("percent.rps"), ncol = 1, pt.size = 0, col = "#0097ff")
VlnPlot(GAD2_APP_2, features = c("percent.rpl"), ncol = 1, pt.size = 0, col = "#0097ff")

#Subset data based on RNA
CAMKII_CTRL_1 <- subset(CAMKII_CTRL_1, subset = nFeature_RNA > 600 & nFeature_RNA < 8000 & percent.mt < 1)
CAMKII_CTRL_2 <- subset(CAMKII_CTRL_2, subset = nFeature_RNA > 600 & nFeature_RNA < 8000 & percent.mt < 1)
CAMKII_APP_1 <- subset(CAMKII_APP_1, subset = nFeature_RNA > 600 & nFeature_RNA < 8000 & percent.mt < 1)
CAMKII_APP_2 <- subset(CAMKII_APP_2, subset = nFeature_RNA > 600 & nFeature_RNA < 8000 & percent.mt < 1)
VGLUT1_CTRL_1 <- subset(VGLUT1_CTRL_1, subset = nFeature_RNA > 600 & nFeature_RNA < 8000 & percent.mt < 1)
VGLUT1_CTRL_2 <- subset(VGLUT1_CTRL_2, subset = nFeature_RNA > 600 & nFeature_RNA < 8000 & percent.mt < 1)
VGLUT1_APP_1 <- subset(VGLUT1_APP_1, subset = nFeature_RNA > 600 & nFeature_RNA < 8000 & percent.mt < 1)
VGLUT1_APP_2 <- subset(VGLUT1_APP_2, subset = nFeature_RNA > 600 & nFeature_RNA < 8000 & percent.mt < 1)
GAD2_CTRL_1 <- subset(GAD2_CTRL_1, subset = nFeature_RNA > 600 & nFeature_RNA < 8000 & percent.mt < 1)
GAD2_CTRL_2 <- subset(GAD2_CTRL_2, subset = nFeature_RNA > 600 & nFeature_RNA < 8000 & percent.mt < 1)
GAD2_APP_1 <- subset(GAD2_APP_1, subset = nFeature_RNA > 600 & nFeature_RNA < 8000 & percent.mt < 1)
GAD2_APP_2 <- subset(GAD2_APP_2, subset = nFeature_RNA > 600 & nFeature_RNA < 8000 & percent.mt < 1)

#Normalising the data
CAMKII_CTRL_1 <- NormalizeData(CAMKII_CTRL_1, normalization.method = "LogNormalize", scale.factor = 10000)
CAMKII_CTRL_2 <- NormalizeData(CAMKII_CTRL_2, normalization.method = "LogNormalize", scale.factor = 10000)
CAMKII_APP_1 <- NormalizeData(CAMKII_APP_1, normalization.method = "LogNormalize", scale.factor = 10000)
CAMKII_APP_2 <- NormalizeData(CAMKII_APP_2, normalization.method = "LogNormalize", scale.factor = 10000)
VGLUT1_CTRL_1 <- NormalizeData(VGLUT1_CTRL_1, normalization.method = "LogNormalize", scale.factor = 10000)
VGLUT1_CTRL_2 <- NormalizeData(VGLUT1_CTRL_2, normalization.method = "LogNormalize", scale.factor = 10000)
VGLUT1_APP_1 <- NormalizeData(VGLUT1_APP_1, normalization.method = "LogNormalize", scale.factor = 10000)
VGLUT1_APP_2 <- NormalizeData(VGLUT1_APP_2, normalization.method = "LogNormalize", scale.factor = 10000)
GAD2_CTRL_1 <- NormalizeData(GAD2_CTRL_1, normalization.method = "LogNormalize", scale.factor = 10000)
GAD2_CTRL_2 <- NormalizeData(GAD2_CTRL_2, normalization.method = "LogNormalize", scale.factor = 10000)
GAD2_APP_1 <- NormalizeData(GAD2_APP_1, normalization.method = "LogNormalize", scale.factor = 10000)
GAD2_APP_2 <- NormalizeData(GAD2_APP_2, normalization.method = "LogNormalize", scale.factor = 10000)

#Identifying highly variable features
CAMKII_CTRL_1 <- FindVariableFeatures(CAMKII_CTRL_1, selection.method = "vst", nfeatures = 5000)
CAMKII_CTRL_2 <- FindVariableFeatures(CAMKII_CTRL_2, selection.method = "vst", nfeatures = 5000)
CAMKII_APP_1 <- FindVariableFeatures(CAMKII_APP_1, selection.method = "vst", nfeatures = 5000)
CAMKII_APP_2 <- FindVariableFeatures(CAMKII_APP_2, selection.method = "vst", nfeatures = 5000)
VGLUT1_CTRL_1 <- FindVariableFeatures(VGLUT1_CTRL_1, selection.method = "vst", nfeatures = 5000)
VGLUT1_CTRL_2 <- FindVariableFeatures(VGLUT1_CTRL_2, selection.method = "vst", nfeatures = 5000)
VGLUT1_APP_1 <- FindVariableFeatures(VGLUT1_APP_1, selection.method = "vst", nfeatures = 5000)
VGLUT1_APP_2 <- FindVariableFeatures(VGLUT1_APP_2, selection.method = "vst", nfeatures = 5000)
GAD2_CTRL_1 <- FindVariableFeatures(GAD2_CTRL_1, selection.method = "vst", nfeatures = 5000)
GAD2_CTRL_2 <- FindVariableFeatures(GAD2_CTRL_2, selection.method = "vst", nfeatures = 5000)
GAD2_APP_1 <- FindVariableFeatures(GAD2_APP_1, selection.method = "vst", nfeatures = 5000)
GAD2_APP_2 <- FindVariableFeatures(GAD2_APP_2, selection.method = "vst", nfeatures = 5000)

#Scaling the data
all.genes <- rownames(CAMKII_CTRL_1)
CAMKII_CTRL_1 <- ScaleData(CAMKII_CTRL_1, features = all.genes)
all.genes <- rownames(CAMKII_CTRL_2)
CAMKII_CTRL_2 <- ScaleData(CAMKII_CTRL_2, features = all.genes)
all.genes <- rownames(CAMKII_APP_1)
CAMKII_APP_1 <- ScaleData(CAMKII_APP_1, features = all.genes)
all.genes <- rownames(CAMKII_APP_2)
CAMKII_APP_2 <- ScaleData(CAMKII_APP_2, features = all.genes)
all.genes <- rownames(VGLUT1_CTRL_1)
VGLUT1_CTRL_1 <- ScaleData(VGLUT1_CTRL_1, features = all.genes)
all.genes <- rownames(VGLUT1_CTRL_2)
VGLUT1_CTRL_2 <- ScaleData(VGLUT1_CTRL_2, features = all.genes)
all.genes <- rownames(VGLUT1_APP_1)
VGLUT1_APP_1 <- ScaleData(VGLUT1_APP_1, features = all.genes)
all.genes <- rownames(VGLUT1_APP_2)
VGLUT1_APP_2 <- ScaleData(VGLUT1_APP_2, features = all.genes)
all.genes <- rownames(GAD2_CTRL_1)
GAD2_CTRL_1 <- ScaleData(GAD2_CTRL_1, features = all.genes)
all.genes <- rownames(GAD2_CTRL_2)
GAD2_CTRL_2 <- ScaleData(GAD2_CTRL_2, features = all.genes)
all.genes <- rownames(GAD2_APP_1)
GAD2_APP_1 <- ScaleData(GAD2_APP_1, features = all.genes)
all.genes <- rownames(GAD2_APP_2)
GAD2_APP_2 <- ScaleData(GAD2_APP_2, features = all.genes)

#Performing linear dimensional reduction
CAMKII_CTRL_1 <- RunPCA(CAMKII_CTRL_1, features = VariableFeatures(object = CAMKII_CTRL_1))
CAMKII_CTRL_2 <- RunPCA(CAMKII_CTRL_2, features = VariableFeatures(object = CAMKII_CTRL_2))
CAMKII_APP_1 <- RunPCA(CAMKII_APP_1, features = VariableFeatures(object = CAMKII_APP_1))
CAMKII_APP_2 <- RunPCA(CAMKII_APP_2, features = VariableFeatures(object = CAMKII_APP_2))
VGLUT1_CTRL_1 <- RunPCA(VGLUT1_CTRL_1, features = VariableFeatures(object = VGLUT1_CTRL_1))
VGLUT1_CTRL_2 <- RunPCA(VGLUT1_CTRL_2, features = VariableFeatures(object = VGLUT1_CTRL_2))
VGLUT1_APP_1 <- RunPCA(VGLUT1_APP_1, features = VariableFeatures(object = VGLUT1_APP_1))
VGLUT1_APP_2 <- RunPCA(VGLUT1_APP_2, features = VariableFeatures(object = VGLUT1_APP_2))
GAD2_CTRL_1 <- RunPCA(GAD2_CTRL_1, features = VariableFeatures(object = GAD2_CTRL_1))
GAD2_CTRL_2 <- RunPCA(GAD2_CTRL_2, features = VariableFeatures(object = GAD2_CTRL_2))
GAD2_APP_1 <- RunPCA(GAD2_APP_1, features = VariableFeatures(object = GAD2_APP_1))
GAD2_APP_2 <- RunPCA(GAD2_APP_2, features = VariableFeatures(object = GAD2_APP_2))

#Find and remove doublets
nExp <- round(ncol(CAMKII_CTRL_1) * 0.05)
CAMKII_CTRL_1 <- doubletFinder(CAMKII_CTRL_1, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)
CAMKII_CTRL_1 <- subset(CAMKII_CTRL_1, cells = rownames(CAMKII_CTRL_1@meta.data)[which(CAMKII_CTRL_1@meta.data$DF.classification == "Singlet")])
nExp <- round(ncol(CAMKII_CTRL_2) * 0.05)
CAMKII_CTRL_2 <- doubletFinder(CAMKII_CTRL_2, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)
CAMKII_CTRL_2 <- subset(CAMKII_CTRL_2, cells = rownames(CAMKII_CTRL_2@meta.data)[which(CAMKII_CTRL_2@meta.data$DF.classification == "Singlet")])
nExp <- round(ncol(CAMKII_APP_1) * 0.05)
CAMKII_APP_1 <- doubletFinder(CAMKII_APP_1, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)
CAMKII_APP_1 <- subset(CAMKII_APP_1, cells = rownames(CAMKII_APP_1@meta.data)[which(CAMKII_APP_1@meta.data$DF.classification == "Singlet")])
nExp <- round(ncol(CAMKII_APP_2) * 0.05)
CAMKII_APP_2 <- doubletFinder(CAMKII_APP_2, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)
CAMKII_APP_2 <- subset(CAMKII_APP_2, cells = rownames(CAMKII_APP_2@meta.data)[which(CAMKII_APP_2@meta.data$DF.classification == "Singlet")])
nExp <- round(ncol(VGLUT1_CTRL_1) * 0.05)
VGLUT1_CTRL_1 <- doubletFinder(VGLUT1_CTRL_1, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)
VGLUT1_CTRL_1 <- subset(VGLUT1_CTRL_1, cells = rownames(VGLUT1_CTRL_1@meta.data)[which(VGLUT1_CTRL_1@meta.data$DF.classification == "Singlet")])
nExp <- round(ncol(VGLUT1_CTRL_2) * 0.05)
VGLUT1_CTRL_2 <- doubletFinder(VGLUT1_CTRL_2, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)
VGLUT1_CTRL_2 <- subset(VGLUT1_CTRL_2, cells = rownames(VGLUT1_CTRL_2@meta.data)[which(VGLUT1_CTRL_2@meta.data$DF.classification == "Singlet")])
nExp <- round(ncol(VGLUT1_APP_1) * 0.05)
VGLUT1_APP_1 <- doubletFinder(VGLUT1_APP_1, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)
VGLUT1_APP_1 <- subset(VGLUT1_APP_1, cells = rownames(VGLUT1_APP_1@meta.data)[which(VGLUT1_APP_1@meta.data$DF.classification == "Singlet")])
nExp <- round(ncol(VGLUT1_APP_2) * 0.05)
VGLUT1_APP_2 <- doubletFinder(VGLUT1_APP_2, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)
VGLUT1_APP_2 <- subset(VGLUT1_APP_2, cells = rownames(VGLUT1_APP_2@meta.data)[which(VGLUT1_APP_2@meta.data$DF.classification == "Singlet")])
nExp <- round(ncol(GAD2_CTRL_1) * 0.05)
GAD2_CTRL_1 <- doubletFinder(GAD2_CTRL_1, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)
GAD2_CTRL_1 <- subset(GAD2_CTRL_1, cells = rownames(GAD2_CTRL_1@meta.data)[which(GAD2_CTRL_1@meta.data$DF.classification == "Singlet")])
nExp <- round(ncol(GAD2_CTRL_2) * 0.05)
GAD2_CTRL_2 <- doubletFinder(GAD2_CTRL_2, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)
GAD2_CTRL_2 <- subset(GAD2_CTRL_2, cells = rownames(GAD2_CTRL_2@meta.data)[which(GAD2_CTRL_2@meta.data$DF.classification == "Singlet")])
nExp <- round(ncol(GAD2_APP_1) * 0.05)
GAD2_APP_1 <- doubletFinder(GAD2_APP_1, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)
GAD2_APP_1 <- subset(GAD2_APP_1, cells = rownames(GAD2_APP_1@meta.data)[which(GAD2_APP_1@meta.data$DF.classification == "Singlet")])
nExp <- round(ncol(GAD2_APP_2) * 0.05)
GAD2_APP_2 <- doubletFinder(GAD2_APP_2, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)
GAD2_APP_2 <- subset(GAD2_APP_2, cells = rownames(GAD2_APP_2@meta.data)[which(GAD2_APP_2@meta.data$DF.classification == "Singlet")])

#Run non-linear dimensional reduction (UMAP/tSNE)
CAMKII_CTRL_1 <- RunUMAP(CAMKII_CTRL_1, dims = 1:50)
CAMKII_CTRL_1 <- RunTSNE(CAMKII_CTRL_1, dims = 1:50)
CAMKII_CTRL_2 <- RunUMAP(CAMKII_CTRL_2, dims = 1:50)
CAMKII_CTRL_2 <- RunTSNE(CAMKII_CTRL_2, dims = 1:50)
CAMKII_APP_1 <- RunUMAP(CAMKII_APP_1, dims = 1:50)
CAMKII_APP_1 <- RunTSNE(CAMKII_APP_1, dims = 1:50)
CAMKII_APP_2 <- RunUMAP(CAMKII_APP_2, dims = 1:50)
CAMKII_APP_2 <- RunTSNE(CAMKII_APP_2, dims = 1:50)
VGLUT1_CTRL_1 <- RunUMAP(VGLUT1_CTRL_1, dims = 1:50)
VGLUT1_CTRL_1 <- RunTSNE(VGLUT1_CTRL_1, dims = 1:50)
VGLUT1_CTRL_2 <- RunUMAP(VGLUT1_CTRL_2, dims = 1:50)
VGLUT1_CTRL_2 <- RunTSNE(VGLUT1_CTRL_2, dims = 1:50)
VGLUT1_APP_1 <- RunUMAP(VGLUT1_APP_1, dims = 1:50)
VGLUT1_APP_1 <- RunTSNE(VGLUT1_APP_1, dims = 1:50)
VGLUT1_APP_2 <- RunUMAP(VGLUT1_APP_2, dims = 1:50)
VGLUT1_APP_2 <- RunTSNE(VGLUT1_APP_2, dims = 1:50)
GAD2_CTRL_1 <- RunUMAP(GAD2_CTRL_1, dims = 1:50)
GAD2_CTRL_1 <- RunTSNE(GAD2_CTRL_1, dims = 1:50)
GAD2_CTRL_2 <- RunUMAP(GAD2_CTRL_2, dims = 1:50)
GAD2_CTRL_2 <- RunTSNE(GAD2_CTRL_2, dims = 1:50)
GAD2_APP_1 <- RunUMAP(GAD2_APP_1, dims = 1:50)
GAD2_APP_1 <- RunTSNE(GAD2_APP_1, dims = 1:50)
GAD2_APP_2 <- RunUMAP(GAD2_APP_2, dims = 1:50)
GAD2_APP_2 <- RunTSNE(GAD2_APP_2, dims = 1:50)

#Merge all data
merged.alldata <- merge(CAMKII_CTRL_1, y= c(CAMKII_CTRL_2, CAMKII_APP_1, CAMKII_APP_2, VGLUT1_CTRL_1, VGLUT1_CTRL_2, VGLUT1_APP_1, VGLUT1_APP_2, GAD2_CTRL_1, GAD2_CTRL_2, GAD2_APP_1, GAD2_APP_2), project = "all.genotype")

#Repeat normalization, variable features, scaling, PCA, UMAP, and tSNE on all data
merged.alldata <- NormalizeData(merged.alldata, normalization.method = "LogNormalize", scale.factor = 10000)
merged.alldata <- FindVariableFeatures(merged.alldata, selection.method = "vst", nfeatures = 5000)
all.genes <- rownames(merged.alldata)
merged.alldata <- ScaleData(merged.alldata, features = all.genes)
merged.alldata <- RunPCA(merged.alldata, features = VariableFeatures(object = merged.alldata))
merged.alldata <- RunUMAP(merged.alldata, dims = 1:50)
merged.alldata <- RunTSNE(merged.alldata, dims = 1:50)

#Label cells by genotype

genotype_mapping <- c(
  "CAMKII_CTRL_1" = "CAMKII_CTRL",
  "CAMKII_CTRL_2" = "CAMKII_CTRL",
  "CAMKII_APP_1" = "CAMKII_APP",
  "CAMKII_APP_2" = "CAMKII_APP",
  "VGLUT1_CTRL_1" = "VGLUT1_CTRL",
  "VGLUT1_CTRL_2" = "VGLUT1_CTRL",
  "VGLUT1_APP_1" = "VGLUT1_APP",
  "VGLUT1_APP_2" = "VGLUT1_APP",
  "GAD2_CTRL_1" = "GAD2_CTRL",
  "GAD2_CTRL_2" = "GAD2_CTRL",
  "GAD2_APP_1" = "GAD2_APP",
  "GAD2_APP_2" = "GAD2_APP"
)

merged.alldata@meta.data$genotype <- genotype_mapping[merged.alldata@meta.data$orig.ident]

#Label cells by mouseline
mouseline_mapping <- c(
  "CAMKII_CTRL_1" = "CAMKII",
  "CAMKII_CTRL_2" = "CAMKII",
  "CAMKII_APP_1" = "CAMKII",
  "CAMKII_APP_2" = "CAMKII",
  "VGLUT1_CTRL_1" = "VGLUT1",
  "VGLUT1_CTRL_2" = "VGLUT1",
  "VGLUT1_APP_1" = "VGLUT1",
  "VGLUT1_APP_2" = "VGLUT1",
  "GAD2_CTRL_1" = "GAD2",
  "GAD2_CTRL_2" = "GAD2",
  "GAD2_APP_1" = "GAD2",
  "GAD2_APP_2" = "GAD2"
)

merged.alldata@meta.data$mouseline <- mouseline_mapping[merged.alldata@meta.data$orig.ident]

merged.alldata <- FindNeighbors(merged.alldata, dims = 1:50)
merged.alldata <- FindClusters(merged.alldata, resolution = 0.5)

Idents(merged.alldata) <- "seurat_clusters"

new.cluster.ids <- c("Oligodendrocyte",
                     "Oligodendrocyte",
                     "Excitatory neuron",
                     "Excitatory neuron",
                     "Microglia",
                     "Excitatory neuron",
                     "Excitatory neuron",
                     "Inhibitory neuron",
                     "Excitatory neuron",
                     "Inhibitory neuron",
                     "Inhibitory neuron",
                     "Excitatory neuron",
                     "Microglia",
                     "Inhibitory neuron",
                     "Inhibitory neuron",
                     "Excitatory neuron",
                     "Inhibitory neuron",
                     "Inhibitory neuron",
                     "Inhibitory neuron",
                     "Oligodendrocyte precursor cell",
                     "Excitatory neuron",
                     "Excitatory neuron",
                     "Inhibitory neuron",
                     "Excitatory neuron",
                     "Astrocyte",
                     "Microglia/Oligodendrocyte",
                     "Inhibitory neuron",
                     "Excitatory neuron",
                     "Inhibitory neuron",
                     "Inhibitory neuron",
                     "Excitatory neuron",
                     "Excitatory neuron",
                     "Inhibitory neuron",
                     "Inhibitory neuron",
                     "Microglia",
                     "Vascular cell",
                     "Oligodendrocyte precursor cell",
                     "Excitatory neuron",
                     "Inhibitory neuron",
                     "Excitatory neuron",
                     "Inhibitory neuron"
)
names(new.cluster.ids) <- levels(merged.alldata)
merged.alldata <- RenameIdents(merged.alldata, new.cluster.ids)
DimPlot(merged.alldata, label = FALSE, pt.size = 0.5)
merged.alldata[["celltype"]] <- Idents(merged.alldata)

Idents(merged.alldata) <- "celltype"

# Dotplot for cell-type specific gene expression (Supplemental Figure 8B)
DotPlot(merged.alldata, features = c("Plp1", "Mog", "Mbp",
                                     "Syt1", "Grin2a",
                                     "Trem2", "Cx3cr1", "Hexb",
                                     "Gad1", "Gad2",
                                     "Pdgfra", "Tnr", "Cspg5",
                                     "Slc1a2", "Gja1",
                                     "Vtn", "Rgs5", "Igfbp7",
                                     "Dcn", "Slc6a13", "Col1a2")) +
  scale_color_distiller(direction = 0) +
  scale_size("% detected", range = c(0,6)) +
  scale_fill_gradientn(colours = viridisLite::mako(100),
                       guide = guide_colorbar(ticks.colour = "black",
                                              frame.colour = "black"),
                       name = "Average\nexpression") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.y = element_blank(),
        axis.title.x = element_blank()) +
  scale_y_discrete(limits=rev)

merged.alldata$celltype.geno <- paste(merged.alldata$celltype, merged.alldata$genotype, sep = "_")
Idents(merged.alldata) <- "celltype.geno"

# Preparing data for vioplot
gene_data <- FetchData(merged.alldata, vars = c("APP695S", "Psen1", "Psen2", "Bace1", "Bace2", "Adam10", "Adam17", "Aph1a", "Aph1b", "Aph1c", "Psenen", "Ncstn"))
treatment_groups <- merged.alldata@meta.data$celltype.geno

group1 <- gene_data[treatment_groups == "Excitatory neuron_CAMKII_CTRL", ]
group2 <- gene_data[treatment_groups == "Excitatory neuron_CAMKII_APP", ]
group3 <- gene_data[treatment_groups == "Excitatory neuron_VGLUT1_CTRL", ]
group4 <- gene_data[treatment_groups == "Excitatory neuron_VGLUT1_APP", ]
group5 <- gene_data[treatment_groups == "Excitatory neuron_GAD2_CTRL", ]
group6 <- gene_data[treatment_groups == "Excitatory neuron_GAD2_APP", ]

group7 <- gene_data[treatment_groups == "Inhibitory neuron_CAMKII_CTRL", ]
group8 <- gene_data[treatment_groups == "Inhibitory neuron_CAMKII_APP", ]
group9 <- gene_data[treatment_groups == "Inhibitory neuron_VGLUT1_CTRL", ]
group10 <- gene_data[treatment_groups == "Inhibitory neuron_VGLUT1_APP", ]
group11 <- gene_data[treatment_groups == "Inhibitory neuron_GAD2_CTRL", ]
group12 <- gene_data[treatment_groups == "Inhibitory neuron_GAD2_APP", ]

# Split violin plot for VGLUT1 Excitatory and Inhibitory neurons (Supplemental Figure 7A)
par(las = 2, mgp = c(4, 1, 0), pin = c(9,3), cex.lab = 1.5, cex.axis = 1.5, cex.main = 1.5)
vioplot(group3, col = "white", plotCentre = "line", side = "left", main = "Glutamatergic neurons")
vioplot(group4, col = "#ff9403", plotCentre = "line", side = "right", add = TRUE)
legend("topright", fill = c("white", "#ff9403"), legend = c("CTRL", "APP"))
title(ylab = "Normalized expression")

par(las = 2, mgp = c(4, 1, 0), pin = c(9,3), cex.lab = 1.5, cex.axis = 1.5, cex.main = 1.5)
vioplot(group9, col = "white", plotCentre = "line", side = "left", main = "GABAergic neurons")
vioplot(group10, col = "#ff9403", plotCentre = "line", side = "right", add = TRUE)
legend("topright", fill = c("white", "#ff9403"), legend = c("CTRL", "APP"))
title(ylab = "Normalized expression")

# Split violin plot for Inhibitory neurons (Supplemental Figure 7B)
par(las = 2, mgp = c(4, 1, 0), pin = c(9,3), cex.lab = 1.5, cex.axis = 1.5, cex.main = 1.5)
vioplot(group5, col = "white", plotCentre = "line", side = "left", main = "Glutamatergic neurons")
vioplot(group6, col = "#0097ff", plotCentre = "line", side = "right", add = TRUE)
legend("topright", fill = c("white", "#0097ff"), legend = c("CTRL", "APP"))
title(ylab = "Normalized expression")

par(las = 2, mgp = c(4, 1, 0), pin = c(9,3), cex.lab = 1.5, cex.axis = 1.5, cex.main = 1.5)
vioplot(group11, col = "white", plotCentre = "line", side = "left", main = "GABAergic neurons")
vioplot(group12, col = "#0097ff", plotCentre = "line", side = "right", add = TRUE)
legend("topright", fill = c("white", "#0097ff"), legend = c("CTRL", "APP"))
title(ylab = "Normalized expression")

# Split violin plot for CAMKII Excitatory and Inhibitory neurons (Supplemental Figure 7C)
par(las = 2, mgp = c(4, 1, 0), pin = c(9,3), cex.lab = 1.5, cex.axis = 1.5, cex.main = 1.5)
vioplot(group1, col = "white", plotCentre = "line", side = "left", main = "Glutamatergic neurons")
vioplot(group2, col = "black", plotCentre = "line", side = "right", add = TRUE)
legend("topright", fill = c("white", "black"), legend = c("CTRL", "APP"))
title(ylab = "Normalized expression")

par(las = 2, mgp = c(4, 1, 0), pin = c(9,3), cex.lab = 1.5, cex.axis = 1.5, cex.main = 1.5)
vioplot(group7, col = "white", plotCentre = "line", side = "left", main = "GABAergic neurons")
vioplot(group8, col = "black", plotCentre = "line", side = "right", add = TRUE)
legend("topright", fill = c("white", "black"), legend = c("CTRL", "APP"))
title(ylab = "Normalized expression")

# Dimplot for all mouselines coloured by celltype (Figure 8A)
DimPlot(merged.alldata, group.by = "celltype", raster = FALSE, alpha = 0.2, reduction = "tsne",
        cols = c("#6A3D9A", "#1F78B4", "#E31A1C", "#A6CEE3", "#FB9B9A", "#FFFF91", "#B2DF8A", "#FDBF6F")) +
  ggtitle(NULL) +
  theme(legend.title = element_blank(),
        plot.title = element_text(hjust = 0.5),
        axis.title = element_text(size = 25),
        title = element_text(size = 20),
        axis.text = element_text(size = 20),
        legend.text = element_text(size =20)) +
  ggplot2::theme_void() +
  NoLegend()

ggsave("Dimplot_ALL_colour-by-celltype.tiff", dpi = 600, width = 8, height = 8, units = "in")

# Subset based on mouseline
CAMKII.subset <- subset(merged.alldata, subset = mouseline == "CAMKII")
VGLUT1.subset <- subset(merged.alldata, subset = mouseline == "VGLUT1")
GAD2.subset <- subset(merged.alldata, subset = mouseline == "GAD2")

# Dimplot for CAMKII coloured by genotype (Supplemental Figure 8C)
DimPlot(CAMKII.subset, group.by = "genotype", cols = c("#A9A9A9", "black"), alpha = 0.4, raster = FALSE, reduction = "tsne") +
  ggtitle(NULL) +
  theme(legend.title = element_blank(),
        plot.title = element_text(hjust = 0.5),
        axis.title = element_text(size = 25),
        title = element_text(size = 20),
        axis.text = element_text(size = 20),
        legend.text = element_text(size = 20)) +
  ggplot2::theme_void() +
  NoLegend()

ggsave("Dimplot_CAMKII_colour-by-genotype.tiff", dpi = 600, width = 8, height = 8, units = "in")

# Dimplot for VGLUT1 coloured by genotype (Figure 8B)
DimPlot(VGLUT1.subset, group.by = "genotype", cols = c("#ff9403", "black"), alpha = 0.4, raster = FALSE, reduction = "tsne") +
  ggtitle(NULL) +
  theme(legend.title = element_blank(),
        plot.title = element_text(hjust = 0.5),
        axis.title = element_text(size = 25),
        title = element_text(size = 20),
        axis.text = element_text(size = 20),
        legend.text = element_text(size = 20)) +
  ggplot2::theme_void() +
  NoLegend()

ggsave("Dimplot_VGLUT1_colour-by-genotype.tiff", dpi = 600, width = 8, height = 8, units = "in")

# Dimplot for GAD2 coloured by genotype (Figure 8C)
DimPlot(GAD2.subset, group.by = "genotype", cols = c("#0097ff", "black"), alpha = 0.4, raster = FALSE, reduction = "tsne") +
  ggtitle(NULL) +
  theme(legend.title = element_blank(),
        plot.title = element_text(hjust = 0.5),
        axis.title = element_text(size = 25),
        title = element_text(size = 20),
        axis.text = element_text(size = 20),
        legend.text = element_text(size = 20)) +
  ggplot2::theme_void() +
  NoLegend()

ggsave("Dimplot_GAD2_colour-by-genotype.tiff", dpi = 600, width = 8, height = 8, units = "in")

# Subset microglia from all samples
microglia.alldata <- subset(merged.alldata, subset = celltype == "Microglia")

#Repeat normalization, variable features, scaling, PCA, UMAP, and tSNE on all data
microglia.alldata <- NormalizeData(microglia.alldata, normalization.method = "LogNormalize", scale.factor = 10000)
microglia.alldata <- FindVariableFeatures(microglia.alldata, selection.method = "vst", nfeatures = 5000)
all.genes <- rownames(microglia.alldata)
microglia.alldata <- ScaleData(microglia.alldata, features = all.genes)
microglia.alldata <- RunPCA(microglia.alldata, features = VariableFeatures(object = microglia.alldata))
microglia.alldata <- RunUMAP(microglia.alldata, dims = 1:50)
microglia.alldata <- RunTSNE(microglia.alldata, dims = 1:50)
microglia.alldata <- FindNeighbors(microglia.alldata, dims = 1:50)
microglia.alldata <- FindClusters(microglia.alldata, resolution = 0.5)

# Subset based on mouseline
microglia.CAMKII.subset <- subset(microglia.alldata, subset = mouseline == "CAMKII")
microglia.VGLUT1.subset <- subset(microglia.alldata, subset = mouseline == "VGLUT1")
microglia.GAD2.subset <- subset(microglia.alldata, subset = mouseline == "GAD2")

# Dimplot on CAMKII microglia coloured by genotype (Supplemental Figure 8G)
DimPlot(microglia.CAMKII.subset, group.by = "genotype", pt.size = 1, cols = c("#A9A9A9", "black")) +
  ggtitle("CAMKII") +
  xlim(-6, 5) +
  ylim(-4, 6) +
  ggplot2::theme_void() +
  NoLegend()

ggsave("Dimplot_CAMKII_microglia_mouseline.tiff", dpi = 300, width = 8, height = 8, units = "in")

# Dimplot on VGLUT1 microglia coloured by genotype (Figure 8H)
DimPlot(microglia.VGLUT1.subset, group.by = "genotype", pt.size = 1, cols = c("#ff9403", "black"), alpha = 0.6) +
  ggtitle(NULL) +
  xlim(-6, 5) +
  ylim(-4, 6) +
  ggplot2::theme_void() +
  NoLegend()

ggsave("Dimplot_VGLUT1_microglia_mouseline.tiff", dpi = 300, width = 8, height = 8, units = "in")

# Dimplot on VGLUT1 microglia coloured by genotype (Figure 8J)
DimPlot(microglia.GAD2.subset, group.by = "genotype", pt.size = 1, cols = c("#0097ff", "black"), alpha = 0.5) +
  ggtitle(NULL) +
  xlim(-6, 5) +
  ylim(-4, 6) +
  ggplot2::theme_void() +
  NoLegend()

ggsave("Dimplot_GAD2_microglia_mouseline.tiff", dpi = 300, width = 8, height = 8, units = "in")

# FindMarkers to identify DEGs
Idents(merged.alldata) <- "genotype"

markers.CAMKII <- FindMarkers(JoinLayers(merged.alldata),
                              ident.1 = "CAMKII_CTRL",
                              ident.2 = "CAMKII_APP",
                              verbose = FALSE)
write.csv(file = "markers_CAMKII.csv", markers.CAMKII)

markers.VGLUT1 <- FindMarkers(JoinLayers(merged.alldata),
                              ident.1 = "VGLUT1_CTRL",
                              ident.2 = "VGLUT1_APP",
                              verbose = FALSE)
write.csv(file = "markers_VGLUT1.csv", markers.VGLUT1)

markers.GAD2 <- FindMarkers(JoinLayers(merged.alldata),
                            ident.1 = "GAD2_CTRL",
                            ident.2 = "GAD2_APP",
                            verbose = FALSE)
write.csv(file = "markers_GAD2.csv", markers.GAD2)

# Define genes to exclude
excluded_genes <- c("Prnp", "Gh", "APP695S")

# Filter out excluded genes
markers.VGLUT1 <- markers.VGLUT1[!rownames(markers.VGLUT1) %in% excluded_genes, ]

# Multiply log2 Fold Change values by -1
markers.VGLUT1$avg_log2FC <- markers.VGLUT1$avg_log2FC * -1

# Add a column for significance based on the cutoffs and categorize
markers.VGLUT1$category <- factor(ifelse(markers.VGLUT1$p_val_adj < 0.05 & abs(markers.VGLUT1$avg_log2FC) > 0.25,
                                         ifelse(markers.VGLUT1$avg_log2FC > 0, "Upregulated", "Downregulated"),
                                         "Not Significant"), levels = c("Upregulated","Downregulated", "Not Significant"))

# List of genes to be highlighted in volcano plot
custom_genes <- c(
  "Cst7",
  "Lyz2",
  "Lpl",
  "Ctsb",
  "Ctsd",
  "Apoe",
  "Gnas",
  "Cd9",
  "Ank",
  "H2-D1",
  "Tyrobp",
  "Axl",
  "Ctsz",
  "Itgax",
  "Clec7a",
  "Fth1",
  "Serpine2",
  "mmu-mir-703",
  "H2-K1",
  "Cadm1",
  "Ccl3",
  "Ctsl",
  "Trem2",
  "Cd68",
  "Csf1",
  "Gm10076",
  "Grn",
  "Igf1",
  "Myo1e",
  "Bin1",
  "P2ry12",
  "Tmem119",
  "Meg3"
)

# Setting alpha_level of all genes to 0.25
markers.VGLUT1$alpha_level <- 0.25

# Highlight custom genes by setting alpha to 1
markers.VGLUT1$alpha_level[rownames(markers.VGLUT1) %in% custom_genes] <- 1

# Matching genes to be highlighted with genes that are significantly regulated in dataset
significant_genes <- markers.VGLUT1[
  rownames(markers.VGLUT1) %in% custom_genes &
    markers.VGLUT1$p_val_adj < 0.05 &
    abs(markers.VGLUT1$avg_log2FC) > 0.25,
]

# Create VGLUT1 volcano plot (Figure 8E)
ggplot(markers.VGLUT1, aes(x = avg_log2FC, y = -log10(p_val_adj), color = category, alpha = alpha_level)) +
  geom_point(size = 3) +
  scale_color_manual(values = c('Upregulated' = 'red', 'Not Significant' = 'grey', 'Downregulated' = 'blue')) +
  scale_alpha_identity() +
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed', color = 'grey') +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = 'dashed', color = 'grey') +
  labs(title = 'VGLUT1 CTRL vs APP', x = 'log2 Fold Change', y = '-log10(p-value)') +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 14)
  ) +
  scale_x_continuous(limits = c(-2, 3), breaks = seq(-2,3,1)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0,100,50)) +
  geom_text_repel(data = significant_genes, aes(label = rownames(significant_genes)), color = "black", segment.color = NA, alpha = 1,
                  box.padding = 0.4, point.padding = 0.4, max.overlaps = 30, nudge_y = 0, nudge_x = 0, size = 6, force = 0.1, force_pull = 0.1) +
  NoLegend()
ggsave("Volcano_plot_VGLUT1_ALL.tiff", dpi = 600, width = 8, height = 8, units = "in")

# Filter out excluded genes
markers.GAD2 <- markers.GAD2[!rownames(markers.GAD2) %in% excluded_genes, ]

# Multiply log2 Fold Change values by -1
markers.GAD2$avg_log2FC <- markers.GAD2$avg_log2FC * -1

# Add a column for significance based on the cutoffs and categorize
markers.GAD2$category <- factor(ifelse(markers.GAD2$p_val_adj < 0.05 & abs(markers.GAD2$avg_log2FC) > 0.25,
                                       ifelse(markers.GAD2$avg_log2FC > 0, "Upregulated", "Downregulated"),
                                       "Not Significant"), levels = c("Upregulated","Downregulated", "Not Significant"))

# Setting alpha_level of all genes to 0.25
markers.GAD2$alpha_level <- 0.25

# Highlight custom genes by setting alpha to 1
markers.GAD2$alpha_level[rownames(markers.GAD2) %in% custom_genes] <- 1

# Matching genes to be highlighted with genes that are significantly regulated in dataset
significant_genes <- markers.GAD2[
  rownames(markers.GAD2) %in% custom_genes &
    markers.GAD2$p_val_adj < 0.05 &
    abs(markers.GAD2$avg_log2FC) > 0.25,
]

# Create GAD2 volcano plot (Figure 8F)
ggplot(markers.GAD2, aes(x = avg_log2FC, y = -log10(p_val_adj), color = category, alpha = alpha_level)) +
  geom_point(size = 3) +
  scale_color_manual(values = c('Upregulated' = 'red', 'Not Significant' = 'grey', 'Downregulated' = 'blue')) +
  scale_alpha_identity() +
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed', color = 'grey') +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = 'dashed', color = 'grey') +
  labs(title = 'GAD2 CTRL vs APP', x = 'log2 Fold Change', y = '-log10(p-value)') +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 14)
  ) +
  scale_x_continuous(limits = c(-2, 2), breaks = seq(-2,2,1)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0,100,50)) +
  geom_text_repel(data = significant_genes, aes(label = rownames(significant_genes)), color = "black", segment.color = NA, alpha = 1,
                  box.padding = 0.4, point.padding = 0.4, max.overlaps = 30, nudge_y = 0, nudge_x = 0, size = 6, force = 0.1, force_pull = 0.1) +
  NoLegend()
ggsave("Volcano_plot_GAD2_ALL.tiff", dpi = 600, width = 8, height = 8, units = "in")

# Filter out excluded genes
markers.CAMKII <- markers.CAMKII[!rownames(markers.CAMKII) %in% excluded_genes, ]

# Multiply log2 Fold Change values by -1
markers.CAMKII$avg_log2FC <- markers.CAMKII$avg_log2FC * -1

# Add a column for significance based on the cutoffs and categorize
markers.CAMKII$category <- factor(ifelse(markers.CAMKII$p_val_adj < 0.05 & abs(markers.CAMKII$avg_log2FC) > 0.25,
                                         ifelse(markers.CAMKII$avg_log2FC > 0, "Upregulated", "Downregulated"),
                                         "Not Significant"), levels = c("Upregulated","Downregulated", "Not Significant"))

# Setting alpha_level of all genes to 0.25
markers.CAMKII$alpha_level <- 0.25

# Highlight custom genes by setting alpha to 1
markers.CAMKII$alpha_level[rownames(markers.CAMKII) %in% custom_genes] <- 1

# Matching genes to be highlighted with genes that are significantly regulated in dataset
significant_genes <- markers.CAMKII[
  rownames(markers.CAMKII) %in% custom_genes &
    markers.CAMKII$p_val_adj < 0.05 &
    abs(markers.CAMKII$avg_log2FC) > 0.25,
]

# Create CAMKII volcano plot (Supplemental Figure 8D)
ggplot(markers.CAMKII, aes(x = avg_log2FC, y = -log10(p_val_adj), color = category, alpha = alpha_level)) +
  geom_point(size = 3) +
  scale_color_manual(values = c('Upregulated' = 'red', 'Not Significant' = 'grey', 'Downregulated' = 'blue')) +
  scale_alpha_identity() +
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed', color = 'grey') +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = 'dashed', color = 'grey') +
  labs(title = 'CAMKII CTRL vs APP', x = 'log2 Fold Change', y = '-log10(p-value)') +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  scale_x_continuous(limits = c(-2.5, 6), breaks = seq(-2,6,1)) +
  scale_y_continuous(limits = c(0, 300), breaks = seq(0,300,100)) +
  geom_text_repel(data = significant_genes, aes(label = rownames(significant_genes)), color = "black", segment.color = NA, size = 6,
                  box.padding = 0.4, point.padding = 0.4, max.overlaps = 30, nudge_y = 0, nudge_x = 0, size = 5, force = 0.1, force_pull = 0.1) +
  NoLegend()
ggsave("Volcano_plot_CAMKII_ALL.tiff", dpi = 600, width = 8, height = 8, units = "in")

# FindMarkers to identify microglial DEGs
Idents(merged.alldata) <- "celltype.geno"

microglia.markers.CAMKII <- FindMarkers(JoinLayers(merged.alldata),
                                        ident.1 = "Microglia_CAMKII_CTRL",
                                        ident.2 = "Microglia_CAMKII_APP",
                                        verbose = FALSE)
write.csv(file = "microglia_markers_CAMKII.csv", microglia.markers.CAMKII)

microglia.markers.VGLUT1 <- FindMarkers(JoinLayers(merged.alldata),
                                        ident.1 = "Microglia_VGLUT1_CTRL",
                                        ident.2 = "Microglia_VGLUT1_APP",
                                        verbose = FALSE)
write.csv(file = "microglia_markers_VGLUT1.csv", microglia.markers.VGLUT1)

microglia.markers.GAD2 <- FindMarkers(JoinLayers(merged.alldata),
                                      ident.1 = "Microglia_GAD2_CTRL",
                                      ident.2 = "Microglia_GAD2_APP",
                                      verbose = FALSE)
write.csv(file = "microglia_markers_GAD2.csv", microglia.markers.GAD2)

# Filter out excluded genes
microglia.markers.VGLUT1 <- microglia.markers.VGLUT1[!rownames(microglia.markers.VGLUT1) %in% excluded_genes, ]

# Multiply log2 Fold Change values by -1
microglia.markers.VGLUT1$avg_log2FC <- microglia.markers.VGLUT1$avg_log2FC * -1

# Add a column for significance based on the cutoffs and categorize
microglia.markers.VGLUT1$category <- factor(ifelse(microglia.markers.VGLUT1$p_val_adj < 0.05 & abs(microglia.markers.VGLUT1$avg_log2FC) > 0.25,
                                                   ifelse(microglia.markers.VGLUT1$avg_log2FC > 0, "Upregulated", "Downregulated"),
                                                   "Not Significant"), levels = c("Upregulated","Downregulated", "Not Significant"))

# Setting alpha_level of all genes to 0.4
microglia.markers.VGLUT1$alpha_level <- 0.4

# Highlight custom genes by setting alpha to 1
microglia.markers.VGLUT1$alpha_level[rownames(microglia.markers.VGLUT1) %in% custom_genes] <- 1

# Matching genes to be highlighted with genes that are significantly regulated in dataset
significant_genes <- microglia.markers.VGLUT1[
  rownames(microglia.markers.VGLUT1) %in% custom_genes &
    microglia.markers.VGLUT1$p_val_adj < 0.05 &
    abs(microglia.markers.VGLUT1$avg_log2FC) > 0.25,
]

# Create VGLUT1 microglial volcano plot (Figure 8G)
ggplot(microglia.markers.VGLUT1, aes(x = avg_log2FC, y = -log10(p_val_adj), color = category, alpha = alpha_level)) +
  geom_point(size = 4) +
  scale_color_manual(values = c('Upregulated' = 'red', 'Not Significant' = 'grey', 'Downregulated' = 'blue')) +
  scale_alpha_identity() +
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed', color = 'grey') +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = 'dashed', color = 'grey') +
  labs(title = 'VGLUT1 microglia CTRL vs APP', x = 'log2 Fold Change', y = '-log10(p-value)') +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14)
  ) +
  scale_x_continuous(limits = c(-3, 7), breaks = seq(-2,6,2)) +
  scale_y_continuous(limits = c(0, 30), breaks = seq(0,30,10)) +
  geom_text_repel(data = significant_genes, aes(label = rownames(significant_genes)), color = "black", segment.color = NA, size = 6,
                  box.padding = 0.4, point.padding = 0.4, max.overlaps = 30, nudge_y = 0, nudge_x = 0, size = 5, force = 0.1, force_pull = 0.1) +
  NoLegend()
ggsave("Volcano_plot_VGLUT1_microglia.tiff", dpi = 600, width = 8, height = 8, units = "in")

# Filter out excluded genes
microglia.markers.GAD2 <- microglia.markers.GAD2[!rownames(microglia.markers.GAD2) %in% excluded_genes, ]

# Multiply log2 Fold Change values by -1
microglia.markers.GAD2$avg_log2FC <- microglia.markers.GAD2$avg_log2FC * -1

# Add a column for significance based on the cutoffs and categorize
microglia.markers.GAD2$category <- factor(ifelse(microglia.markers.GAD2$p_val_adj < 0.05 & abs(microglia.markers.GAD2$avg_log2FC) > 0.25,
                                                 ifelse(microglia.markers.GAD2$avg_log2FC > 0, "Upregulated", "Downregulated"),
                                                 "Not Significant"), levels = c("Upregulated","Downregulated", "Not Significant"))

# Setting alpha_level of all genes to 0.4
microglia.markers.GAD2$alpha_level <- 0.4

# Highlight custom genes by setting alpha to 1
microglia.markers.GAD2$alpha_level[rownames(microglia.markers.GAD2) %in% custom_genes] <- 1

# Matching genes to be highlighted with genes that are significantly regulated in dataset
significant_genes <- microglia.markers.GAD2[
  rownames(microglia.markers.GAD2) %in% custom_genes &
    microglia.markers.GAD2$p_val_adj < 0.05 &
    abs(microglia.markers.GAD2$avg_log2FC) > 0.25,
]

# Create GAD2 microglial volcano plot (Figure 8I)
ggplot(microglia.markers.GAD2, aes(x = avg_log2FC, y = -log10(p_val_adj), color = category, alpha = alpha_level)) +
  geom_point(size = 4) +
  scale_color_manual(values = c('Upregulated' = 'red', 'Not Significant' = 'grey', 'Downregulated' = 'blue')) +
  scale_alpha_identity() +
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed', color = 'grey') +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = 'dashed', color = 'grey') +
  labs(title = 'GAD2 microglia CTRL vs APP', x = 'log2 Fold Change', y = '-log10(p-value)') +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14)
  ) +
  scale_x_continuous(limits = c(-3, 7), breaks = seq(-2,6,2)) +
  scale_y_continuous(limits = c(0, 30), breaks = seq(0,30,10)) +
  geom_text_repel(data = significant_genes, aes(label = rownames(significant_genes)), color = "black", segment.color = NA, size = 6,
                  box.padding = 0.4, point.padding = 0.4, max.overlaps = 30, nudge_y = 0.2, nudge_x = 0, size = 5, force = 0.1, force_pull = 0.1) +
  NoLegend()
ggsave("Volcano_plot_GAD2_microglia.tiff", dpi = 600, width = 8, height = 8, units = "in")

# Filter out excluded genes
microglia.markers.CAMKII <- microglia.markers.CAMKII[!rownames(microglia.markers.CAMKII) %in% excluded_genes, ]

# Multiply log2 Fold Change values by -1
microglia.markers.CAMKII$avg_log2FC <- microglia.markers.CAMKII$avg_log2FC * -1

# Add a column for significance based on the cutoffs and categorize
microglia.markers.CAMKII$category <- factor(ifelse(microglia.markers.CAMKII$p_val_adj < 0.05 & abs(microglia.markers.CAMKII$avg_log2FC) > 0.25,
                                                   ifelse(microglia.markers.CAMKII$avg_log2FC > 0, "Upregulated", "Downregulated"),
                                                   "Not Significant"), levels = c("Upregulated","Downregulated", "Not Significant"))

# Setting alpha_level of all genes to 0.4
microglia.markers.CAMKII$alpha_level <- 0.4

# Highlight custom genes by setting alpha to 1
microglia.markers.CAMKII$alpha_level[rownames(microglia.markers.CAMKII) %in% custom_genes] <- 1

# Matching genes to be highlighted with genes that are significantly regulated in dataset
significant_genes <- microglia.markers.CAMKII[
  rownames(microglia.markers.CAMKII) %in% custom_genes &
    microglia.markers.CAMKII$p_val_adj < 0.05 &
    abs(microglia.markers.CAMKII$avg_log2FC) > 0.25,
]

# Create CAMKII microglial volcano plot (Supplemental Figure 8F)
ggplot(microglia.markers.CAMKII, aes(x = avg_log2FC, y = -log10(p_val_adj), color = category, alpha = alpha_level)) +
  geom_point(size = 4) +
  scale_color_manual(values = c('Upregulated' = 'red', 'Not Significant' = 'grey', 'Downregulated' = 'blue')) +
  scale_alpha_identity() +
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed', color = 'grey') +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = 'dashed', color = 'grey') +
  labs(title = 'CAMKII microglia CTRL vs APP', x = 'log2 Fold Change', y = '-log10(p-value)') +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  scale_x_continuous(limits = c(-5, 10), breaks = seq(-4,6,2)) +
  scale_y_continuous(limits = c(0, 200), breaks = seq(0,200,50)) +
  geom_text_repel(data = significant_genes, aes(label = rownames(significant_genes)), color = "black", segment.color = NA, alpha = 1, size = 6,
                  box.padding = 0.4, point.padding = 0.4, max.overlaps = 30, nudge_y = 0.2, nudge_x = 0, size = 5, force = 0.1, force_pull = 0.1) +
  NoLegend()
ggsave("Volcano_plot_CAMKII_microglia.tiff", dpi = 600, width = 8, height = 8, units = "in")

# Preparing data for Heatmap
microglia.noCAMKII <- subset(microglia.alldata, subset = mouseline != "CAMKII")

# List of genes to be used to make microglial Heatmap
custom_genes <- c("Mamdc2",
                  "Srebf2",
                  "Lyz2",
                  "Cd83",
                  "Trem2",
                  "H2-K1",
                  "Ctsb",
                  "Igf1",
                  "Csf2ra",
                  "Axl",
                  "Serpine2",
                  "Ank",
                  "Rassf3",
                  "Abcd2",
                  "Cpd",
                  "Hif1a",
                  "Cd9",
                  "H2-D1",
                  "Lpl",
                  "Usp12",
                  "Crlf2",
                  "Baiap2l2",
                  "Ctsl",
                  "Apoe",
                  "St8sia6",
                  "Itgax",
                  "Gng12",
                  "Nrp1",
                  "Csf1",
                  "Cadm1",
                  "Grn",
                  "Plekhm2",
                  "Etl4",
                  "Adarb1",
                  "Tyrobp",
                  "Cd68",
                  "Tgfbr2",
                  "Myo1e",
                  "Acaca",
                  "Plekha1",
                  "Bcl2",
                  "Ptprc",
                  "Cd48",
                  "Apbb2",
                  "Cd84",
                  "Fam20c",
                  "Kcnj2",
                  "Slc25a25",
                  "Ctsd",
                  "Plek",
                  "Ccl3",
                  "Ccl4",
                  "Gnas",
                  "Ctsz",
                  "Cst7",
                  "Abhd12",
                  "Elmo1",
                  "Bin1",
                  "Asb2",
                  "Med12l",
                  "Zfp710",
                  "Slco2b1",
                  "Itga9"
)

# Ensure genes are present in the Seurat object
valid_genes <- custom_genes[custom_genes %in% rownames(microglia.noCAMKII)]

# Extract scaled expression data for these genes
expr_subset <- GetAssayData(JoinLayers(microglia.noCAMKII), slot = "data")[valid_genes, ]

# Extract names for replicates
genotypes <- microglia.noCAMKII@meta.data$orig.ident

# Average expression data for genes of interest across different replicates
avg_expr <- sapply(unique(genotypes), function(gt) {
  cells <- WhichCells(microglia.noCAMKII, expression = orig.ident == gt)
  rowMeans(expr_subset[, cells])
})

# Define column order
desired_order <- c("VGLUT1_APP_1", "VGLUT1_APP_2", "VGLUT1_CTRL_1", "VGLUT1_CTRL_2", "GAD2_APP_1", "GAD2_APP_2", "GAD2_CTRL_1", "GAD2_CTRL_2")

# Scale each row to mean 0 and sd 1
avg_expr_scaled <- t(scale(t(avg_expr), center = TRUE, scale = TRUE))

# Reorder the columns of the matrix
avg_expr_scaled_ordered <- avg_expr_scaled[, desired_order]

# Transpose data for heatmap
avg_expr_scaled_transposed <- t(avg_expr_scaled_ordered)

#Generate microglial heatmap (Figure 8K)
tiff("heatmap_highres.tif", width = 31, height = 4, units = "in", res = 600)
pheatmap(avg_expr_scaled_transposed,
         color = colorRampPalette(c("#0101FF", "white", "#D50000"))(100),
         cluster_rows = FALSE,
         cluster_cols = TRUE,
         fontsize = 12,
         show_rownames = TRUE,
         show_colnames = TRUE,
         cellwidth = 20,
         cellheight = 20,
         angle_col = 45,
         main = "")
dev.off()
