# -----------------------------------------------------------------------------
# Shared single-cell pipeline for the LNCaP xenograft experiments
#
# The xenograft libraries are aligned to a hybrid human/mouse reference, so
# every experiment goes through the same steps:
#
#   1. read the 10x matrices and strip the species prefix from the gene IDs
#   2. per-cell QC metrics (mitochondrial, ribosomal, haemoglobin, platelet)
#   3. removal of outlying cells (multivariate outlyingness on QC metrics)
#   4. doublet detection with DoubletFinder
#   5. normalisation, PCA, UMAP and clustering over a range of resolutions
#   6. assignment of clusters to the human or the mouse compartment, and
#      splitting of the object by species
#
# Source this file from the per-experiment scripts (01_*.R … 04_*.R), which
# only provide the samples, the clustering resolution and the cluster-to-
# species assignment.
#
# Parameters follow the Methods section: LogNormalize with scale.factor = 1000,
# 2,000 variable features (vst), PCA on 40 components, DoubletFinder for
# doublet removal, clustering over resolutions 0.1-1.0, UMAP on the first
# 30 PCs.
#
# Versions used: Seurat 4.3.0, scater 1.22.0, robustbase 0.95-0,
# DoubletFinder 2.0.3, clustree 0.5.1.
# -----------------------------------------------------------------------------

library(Seurat)
library(SingleCellExperiment)
library(scater)
library(scuttle)
library(robustbase)
library(DoubletFinder)
library(clustree)
library(ggplot2)

## Gene sets used for the QC metrics -------------------------------------------
mito_genes_human <- c("ENSG00000198888", "ENSG00000198763", "ENSG00000198886",
                      "ENSG00000198786", "ENSG00000198695", "ENSG00000198840",
                      "ENSG00000212907", "ENSG00000198804", "ENSG00000198899",
                      "ENSG00000228253", "ENSG00000198727", "ENSG00000198712",
                      "ENSG00000198938")
mito_genes_mouse <- c("ENSMUSG00000064341", "ENSMUSG00000064345", "ENSMUSG00000064363",
                      "ENSMUSG00000064367", "ENSMUSG00000064368", "ENSMUSG00000064360",
                      "ENSMUSG00000065947", "ENSMUSG00000064358", "ENSMUSG00000064351",
                      "ENSMUSG00000064354", "ENSMUSG00000064356", "ENSMUSG00000064357",
                      "ENSMUSG00000064370")
hb_genes_mouse   <- c("ENSMUSG00000073940", "ENSMUSG00000052305", "ENSMUSG00000083216",
                      "ENSMUSG00000078621", "ENSMUSG00000052217", "ENSMUSG00000085700",
                      "ENSMUSG00000052187", "ENSMUSG00000055609", "ENSMUSG00000069919",
                      "ENSMUSG00000069917", "ENSMUSG00000114969", "ENSMUSG00000084893",
                      "ENSMUSG00000024486", "ENSMUSG00000020295", "ENSMUSG00000073063",
                      "ENSMUSG00000019977")
plat_genes_mouse <- c("ENSMUSG00000029373", "ENSMUSG00000020717")

# ribosomal gene IDs for both species (ens.rb.hs / ens.rb.mm)
load("data/scrnaseq/ribosomal_genes.RData")
ribo_genes_human <- ens.rb.hs
ribo_genes_mouse <- ens.rb.mm[which(ens.rb.mm != "ENSMUSG00000024952")]

## 1. Read the 10x matrices ----------------------------------------------------
read_hybrid_10x <- function(dir_h5) {
  targets <- dir(dir_h5, pattern = "*.h5", full.names = TRUE)
  raw <- list()
  for (i in seq_along(targets)) {
    raw[[i]] <- Read10X_h5(targets[i], use.names = FALSE)
    # keep the Ensembl ID, drop the version suffix and the species prefix
    keep <- grep(cbind(unlist(strsplit(rownames(raw[[i]]), ".", fixed = TRUE))),
                 pattern = "ENS")
    rownames(raw[[i]]) <-
      cbind(unlist(strsplit(rownames(raw[[i]]), ".", fixed = TRUE)))[keep]
    rownames(raw[[i]]) <- gsub("GRCh38_", "", rownames(raw[[i]]))
    rownames(raw[[i]]) <- gsub("GRCm39_", "", rownames(raw[[i]]))
    raw[[i]] <- raw[[i]][which(!duplicated(rownames(raw[[i]]))), ]
  }
  names(raw) <- gsub("_filtered_feature_bc_matrix.h5", "", basename(targets))
  raw
}

## 2. Seurat objects and per-cell QC metrics -----------------------------------
build_samples <- function(raw) {
  samples <- lapply(names(raw), function(n) CreateSeuratObject(raw[[n]], project = n))
  names(samples) <- names(raw)

  for (i in seq_along(samples)) {
    s <- samples[[i]]
    s@meta.data$log10GenesPerUMI <- log10(s$nFeature_RNA) / log10(s$nCount_RNA)
    s$mitoRatio.hs  <- PercentageFeatureSet(s, features = mito_genes_human) / 100
    s$mitoRatio.mus <- PercentageFeatureSet(s, features = mito_genes_mouse) / 100
    s$riboRatio.hs  <- PercentageFeatureSet(s, features = ribo_genes_human) / 100
    s$riboRatio.mus <- PercentageFeatureSet(s, features = ribo_genes_mouse) / 100
    s$hbRatio.mus   <- PercentageFeatureSet(s, features = hb_genes_mouse) / 100
    s$platRatio.mus <- PercentageFeatureSet(s, features = plat_genes_mouse) / 100
    samples[[i]] <- s
  }
  samples
}

## 3. Outlying cells -----------------------------------------------------------
# cells are flagged on total counts, detected genes and mitochondrial and
# ribosomal content of both species, combined into a single outlyingness score
remove_outliers <- function(seu) {
  sce <- as.SingleCellExperiment(seu)

  df.hs <- perCellQCMetrics(sce, subsets = list(Mito = mito_genes_human,
                                                Ribo = ribo_genes_human))
  df.mm <- perCellQCMetrics(sce, subsets = list(Mito = mito_genes_mouse,
                                                Ribo = ribo_genes_mouse))
  stats <- cbind(log10(df.hs$sum),
                 log10(df.hs$detected),
                 df.hs$subsets_Mito_percent + df.mm$subsets_Mito_percent,
                 df.hs$subsets_Ribo_percent + df.mm$subsets_Ribo_percent)

  outlying <- adjOutlyingness(stats, only.outlyingness = TRUE)
  multi.outlier <- isOutlier(outlying, type = "both")
  print(summary(multi.outlier))

  colData(sce) <- cbind(colData(sce), outlier = paste(multi.outlier))
  sce[, which(colData(sce)[, "outlier"] == "FALSE")]
}

## 4. Doublets -----------------------------------------------------------------
find_doublets <- function(sce, seed = 12345) {
  seu <- as.Seurat(sce)
  seu <- NormalizeData(seu, normalization.method = "LogNormalize",
                       scale.factor = 1000)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
  seu <- ScaleData(seu)
  seu <- RunPCA(seu, npcs = 40)
  set.seed(seed)
  seu <- RunTSNE(seu, dims = 1:10)
  seu <- RunUMAP(seu, dims = 1:10)
  seu <- FindNeighbors(seu, reduction = "pca", dims = 1:20)
  seu <- FindClusters(seu, resolution = 0.5)

  # pK identification without ground truth
  set.seed(seed + 1)
  sweep.res <- paramSweep_v3(seu, PCs = 1:10, sct = FALSE)
  bcmvn <- find.pK(summarizeSweep(sweep.res, GT = FALSE))
  pk <- as.numeric(as.vector(bcmvn$pK)[which.max(bcmvn$BCmetric)])

  # expected doublets: 7.5% rate, corrected for homotypic doublets
  seu <- AddMetaData(seu, colnames(seu), col.name = "cell.names")
  homotypic.prop <- modelHomotypic(seu@meta.data$seurat_clusters)
  nExp_poi <- round(0.075 * ncol(seu))
  nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))

  seu <- doubletFinder_v3(seu, PCs = 1:10, pN = 0.25, pK = pk,
                          nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
  pann_col <- grep("^pANN_", colnames(seu@meta.data), value = TRUE)[1]
  seu <- doubletFinder_v3(seu, PCs = 1:10, pN = 0.25, pK = pk,
                          nExp = nExp_poi.adj, reuse.pANN = pann_col, sct = FALSE)

  df_col <- grep("^DF.classifications_", colnames(seu@meta.data), value = TRUE)
  doublets <- seu@meta.data$cell.names[seu@meta.data[[tail(df_col, 1)]] == "Doublet"]

  list(object = seu, doublets = doublets)
}

## 5. Main object: filtering, embedding and clustering -------------------------
process_object <- function(seu, doublets, umap_dims = 30, min_features = 300,
                           ident_levels = NULL) {
  seu <- seu[, !colnames(seu) %in% doublets]
  seu <- subset(seu, subset = nFeature_RNA > min_features)

  if (!is.null(ident_levels)) {
    seu$orig.ident <- factor(seu$orig.ident, levels = ident_levels)
  }

  seu <- NormalizeData(seu, normalization.method = "LogNormalize",
                       scale.factor = 1000)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
  seu <- ScaleData(seu)
  seu <- RunPCA(seu, npcs = 40)
  seu <- RunUMAP(seu, dims = 1:umap_dims, reduction = "pca")
  seu <- FindNeighbors(seu, dims = 1:40)
  seu <- FindClusters(seu, resolution = seq(from = 0.1, to = 1, by = 0.1))
  seu
}

## 6. Human / mouse compartments -----------------------------------------------
# cluster identity is decided from the cluster markers (ROC test): clusters
# whose top markers are human genes are assigned to the tumour compartment
cluster_markers_roc <- function(seu) {
  DefaultAssay(seu) <- "RNA"
  clusters <- levels(Idents(seu))
  markers <- lapply(clusters, function(cl) {
    FindMarkers(seu, ident.1 = cl, ident.2 = NULL, test.use = "roc",
                only.pos = TRUE, verbose = FALSE)
  })
  names(markers) <- clusters
  markers
}

split_species <- function(seu, human_clusters, mouse_clusters) {
  human_cells <- names(Idents(seu))[Idents(seu) %in% human_clusters]
  mouse_cells <- names(Idents(seu))[Idents(seu) %in% mouse_clusters]
  message(length(human_cells), " human cells, ", length(mouse_cells), " mouse cells")

  list(
    human = seu[grep("^ENSG", rownames(seu)), human_cells],
    mouse = seu[grep("^ENSM", rownames(seu)), mouse_cells]
  )
}
