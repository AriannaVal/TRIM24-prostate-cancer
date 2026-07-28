# Multi-dataset integration with Seurat anchors
# Mirrors: "Integration of Multiple Single-Cell Datasets"
# Seurat v4, SCTransform normalization, FindIntegrationAnchors / IntegrateData

suppressMessages(library(Seurat))

dataset_paths <- list.files("data/scrnaseq/per_dataset", pattern = "\\.rds$", full.names = TRUE)
seu_list <- lapply(dataset_paths, readRDS)

seu_list <- lapply(seu_list, SCTransform)

features <- SelectIntegrationFeatures(object.list = seu_list, nfeatures = 3000)
seu_list <- PrepSCTIntegration(object.list = seu_list, anchor.features = features)

anchors <- FindIntegrationAnchors(
  object.list = seu_list,
  normalization.method = "SCT",
  anchor.features = features
)

integrated <- IntegrateData(anchorset = anchors, normalization.method = "SCT")

DefaultAssay(integrated) <- "integrated"
integrated <- RunPCA(integrated)
integrated <- RunUMAP(integrated, dims = 1:30)
integrated <- FindNeighbors(integrated, dims = 1:30)
integrated <- FindClusters(integrated)

# Downstream marker/DE analyses should use the original 'RNA' assay
DefaultAssay(integrated) <- "RNA"

saveRDS(integrated, "results/scrnaseq/integrated_seurat.rds")
