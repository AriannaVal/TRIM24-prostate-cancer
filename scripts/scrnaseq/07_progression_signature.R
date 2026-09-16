# -----------------------------------------------------------------------------
# Disease progression signature
#
# The progression line is built from the untreated arms only: tumour cells
# before castration, in residual disease (vehicle) and at relapse (vehicle).
# Differential expression between relapse and pre-castration defines the
# progression signature used throughout the paper (top 200 genes by log2FC).
#
# Input: human compartments produced by the pipeline (00_pipeline.R); the
# pre-castration dataset is processed in the same way as the others.
# Output: results/scrnaseq/progression_signature.txt, read by 05_downstream_scoring.R
# -----------------------------------------------------------------------------

library(Seurat)
library(clustree)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(ggplot2)

outdir <- "results/scrnaseq"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## Untreated arms --------------------------------------------------------------
hs.precx    <- readRDS("results/scrnaseq/precx/precx_human.rds")
hs.residual <- readRDS("results/scrnaseq/residual/residual_human.rds")
hs.regrowth <- readRDS("results/scrnaseq/regrowth/regrowth_human.rds")

# cells are prefixed with the treatment arm when the objects are merged
# (see 01_residual.R / 02_regrowth.R), so the vehicle cells can be selected
# by name
vehicle_cells <- function(seu) grep("^vehicle", colnames(seu), value = TRUE)

counts <- list(
  pre          = GetAssayData(hs.precx, slot = "counts"),
  veh_residual = GetAssayData(hs.residual, slot = "counts")[, vehicle_cells(hs.residual)],
  veh_regrowth = GetAssayData(hs.regrowth, slot = "counts")[, vehicle_cells(hs.regrowth)]
)

samples <- lapply(names(counts), function(n) CreateSeuratObject(counts[[n]], project = n))
names(samples) <- names(counts)

all.merged_prog <- merge(samples$pre,
                         c(samples$veh_residual, samples$veh_regrowth),
                         add.cell.ids = c("preCx", "vehicle_residual", "vehicle_regrowth"))
all.merged_prog$orig.ident <- factor(all.merged_prog$orig.ident,
                                     levels = c("pre", "veh_residual", "veh_regrowth"))

## Embedding and clustering ----------------------------------------------------
set.seed(1234)
all.merged_prog <- NormalizeData(all.merged_prog, normalization.method = "LogNormalize",
                                 scale.factor = 1000)
all.merged_prog <- FindVariableFeatures(all.merged_prog, selection.method = "vst",
                                        nfeatures = 2000)
all.merged_prog <- ScaleData(all.merged_prog)
all.merged_prog <- RunPCA(all.merged_prog, npcs = 40)
all.merged_prog <- RunUMAP(all.merged_prog, dims = 1:30, reduction = "pca")
all.merged_prog <- FindNeighbors(all.merged_prog, dims = 1:40)
all.merged_prog <- FindClusters(all.merged_prog, resolution = seq(from = 0.1, to = 1, by = 0.1))

clustree(all.merged_prog, prefix = "RNA_snn_res.")
Idents(all.merged_prog) <- "RNA_snn_res.0.5"

ggsave(file.path(outdir, "progression_umap.pdf"),
       DimPlot(all.merged_prog, reduction = "umap", label = TRUE, label.size = 6,
               split.by = "orig.ident", pt.size = 0.1),
       width = 12, height = 4)

## Gene annotation and cell cycle ---------------------------------------------
gene_annot_hs <- data.frame(
  SYMBOL = mapIds(org.Hs.eg.db, keys = rownames(all.merged_prog), column = "SYMBOL",
                  keytype = "ENSEMBL", multiVals = "first"),
  ENTREZ = mapIds(org.Hs.eg.db, keys = rownames(all.merged_prog), column = "ENTREZID",
                  keytype = "ENSEMBL", multiVals = "first")
)

s.genes   <- rownames(gene_annot_hs)[gene_annot_hs$SYMBOL %in% cc.genes$s.genes]
g2m.genes <- rownames(gene_annot_hs)[gene_annot_hs$SYMBOL %in% cc.genes$g2m.genes]
all.merged_prog <- CellCycleScoring(all.merged_prog, s.features = s.genes,
                                    g2m.features = g2m.genes, set.ident = FALSE)

ggsave(file.path(outdir, "progression_cellcycle.pdf"),
       DimPlot(all.merged_prog, group.by = "Phase", split.by = "orig.ident", pt.size = 0.5),
       width = 9, height = 3.5)

## Differential expression along the progression line --------------------------
all.merged_prog@active.assay <- "RNA"
Idents(all.merged_prog) <- all.merged_prog$orig.ident

de_mast <- function(seu, ident.1, ident.2) {
  res <- FindMarkers(seu, ident.1 = ident.1, ident.2 = ident.2,
                     test.use = "MAST", logfc.threshold = 0, verbose = TRUE)
  res <- data.frame(res, stringsAsFactors = FALSE)
  res$SYMBOL <- gene_annot_hs[rownames(res), "SYMBOL"]
  res$ENTREZ <- gene_annot_hs[rownames(res), "ENTREZ"]
  res <- res[!is.na(res$ENTREZ) & !duplicated(res$ENTREZ), ]
  res <- res[!is.na(res$SYMBOL) & !duplicated(res$SYMBOL), ]
  res
}

regvspre <- de_mast(all.merged_prog, "veh_regrowth", "pre")
resvspre <- de_mast(all.merged_prog, "veh_residual", "pre")
regvsres <- de_mast(all.merged_prog, "veh_regrowth", "veh_residual")

write.csv(regvspre, file.path(outdir, "de_regrowth_vs_pre.csv"))
write.csv(resvspre, file.path(outdir, "de_residual_vs_pre.csv"))
write.csv(regvsres, file.path(outdir, "de_regrowth_vs_residual.csv"))

## Progression signature -------------------------------------------------------
# the 200 genes most up-regulated at relapse relative to pre-castration
ranked <- regvspre[order(regvspre$avg_log2FC, decreasing = TRUE), ]
sig_regVSpre        <- rownames(ranked)[1:200]
sig_regVSpre_symbol <- ranked$SYMBOL[1:200]

writeLines(sig_regVSpre, file.path(outdir, "progression_signature.txt"))
writeLines(sig_regVSpre_symbol, file.path(outdir, "progression_signature_symbols.txt"))

saveRDS(all.merged_prog, file.path(outdir, "progression_line.rds"))
