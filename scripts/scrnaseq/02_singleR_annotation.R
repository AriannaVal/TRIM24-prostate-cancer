# Mouse-cell annotation with SingleR
# Mirrors: "Cell Type Annotation (Mouse Subset)"
# SingleR v1.8.1, references: ImmGenData + MouseRNAseqData (celldex)

suppressMessages({
  library(Seurat)
  library(SingleR)
  library(celldex)
  library(SingleCellExperiment)
})

seu_mouse <- readRDS("results/scrnaseq/pdx_mouse_subset.rds")
sce <- as.SingleCellExperiment(seu_mouse)

ref_immgen <- ImmGenData()
ref_mouse_rnaseq <- MouseRNAseqData()

# single-cell mode
pred_sc_immgen <- SingleR(test = sce, ref = ref_immgen, labels = ref_immgen$label.main)
pred_sc_mouse  <- SingleR(test = sce, ref = ref_mouse_rnaseq, labels = ref_mouse_rnaseq$label.main)

# cluster mode (labels assigned on averaged expression per Seurat cluster)
pred_cluster_immgen <- SingleR(test = sce, ref = ref_immgen, labels = ref_immgen$label.main,
                                clusters = seu_mouse$seurat_clusters)
pred_cluster_mouse  <- SingleR(test = sce, ref = ref_mouse_rnaseq, labels = ref_mouse_rnaseq$label.main,
                                clusters = seu_mouse$seurat_clusters)

seu_mouse$singleR_immgen_sc  <- pred_sc_immgen$labels
seu_mouse$singleR_mouseref_sc <- pred_sc_mouse$labels
seu_mouse$singleR_immgen_cluster <- pred_cluster_immgen$labels[as.character(seu_mouse$seurat_clusters)]
seu_mouse$singleR_mouseref_cluster <- pred_cluster_mouse$labels[as.character(seu_mouse$seurat_clusters)]

saveRDS(seu_mouse, "results/scrnaseq/pdx_mouse_annotated.rds")
