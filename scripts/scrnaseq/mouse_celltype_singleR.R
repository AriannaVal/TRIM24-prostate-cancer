# -----------------------------------------------------------------------------
# Reference-based cell type annotation of the mouse (stromal / immune)
# compartment
#
# The clusters assigned to the mouse compartment by the per-experiment scripts are
# annotated with SingleR against two built-in references, both at the level of
# single cells and of whole clusters. Cluster-level labels are the ones used to
# describe the tumour microenvironment.
# -----------------------------------------------------------------------------

library(Seurat)
library(SingleR)
library(celldex)
library(SingleCellExperiment)

## Datasets --------------------------------------------------------------------
datasets <- list(
  residual  = list(file = "results/scrnaseq/residual/residual_mouse.rds",
                   cluster_col = "RNA_snn_res.0.4"),
  regrowth  = list(file = "results/scrnaseq/regrowth/regrowth_mouse.rds",
                   cluster_col = "RNA_snn_res.0.7"),
  knockdown = list(file = "results/scrnaseq/knockdown/knockdown_mouse.rds",
                   cluster_col = "RNA_snn_res.0.6"),
  enza      = list(file = "results/scrnaseq/enza/enza_mouse.rds",
                   cluster_col = "RNA_snn_res.0.1")
)

outdir <- "results/scrnaseq/mouse_annotation"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## References ------------------------------------------------------------------
# Ensembl identifiers, to match the count matrices
immgen.se <- ImmGenData(ensembl = TRUE, cell.ont = "all")
mouse.se  <- MouseRNAseqData(ensembl = TRUE, cell.ont = "all")

## Annotation ------------------------------------------------------------------
for (dataset in names(datasets)) {
  cfg <- datasets[[dataset]]
  seu <- readRDS(cfg$file)
  sce <- as.SingleCellExperiment(seu)
  clusters <- sce@colData[[cfg$cluster_col]]

  annotations <- list(
    immgen_cell    = SingleR(test = sce, ref = immgen.se, assay.type.test = 1,
                             labels = immgen.se$label.main),
    immgen_cluster = SingleR(test = sce, ref = immgen.se, assay.type.test = 1,
                             method = "cluster", clusters = clusters,
                             labels = immgen.se$label.main),
    mouseref_cell    = SingleR(test = sce, ref = mouse.se, assay.type.test = 1,
                               labels = mouse.se$label.main),
    mouseref_cluster = SingleR(test = sce, ref = mouse.se, assay.type.test = 1,
                               method = "cluster", clusters = clusters,
                               labels = mouse.se$label.main)
  )

  print(table(annotations$immgen_cluster$labels))

  # carry the labels back into the Seurat object
  seu$singleR_immgen        <- annotations$immgen_cell$labels
  seu$singleR_mouseref      <- annotations$mouseref_cell$labels
  seu$singleR_immgen_cluster <-
    annotations$immgen_cluster$labels[as.character(clusters)]

  saveRDS(seu, file.path(outdir, paste0(dataset, "_mouse_annotated.rds")))
  write.csv(data.frame(cluster = rownames(annotations$immgen_cluster),
                       immgen  = annotations$immgen_cluster$labels,
                       mouseref = annotations$mouseref_cluster$labels),
            file.path(outdir, paste0("cluster_labels_", dataset, ".csv")),
            row.names = FALSE)
}
