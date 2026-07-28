# PCA/UMAP + clustering + human vs. mouse cluster assignment (PDX scRNA-seq)
# Mirrors: "Species Discrimination and Downstream Analysis"
# Seurat v4.3.0, FindMarkers with ROC test

suppressMessages(library(Seurat))

seu <- readRDS("data/scrnaseq/pdx_raw_seurat.rds")

seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu)
seu <- ScaleData(seu)
seu <- RunPCA(seu)
seu <- RunUMAP(seu, dims = 1:30)
seu <- FindNeighbors(seu, dims = 1:30)
seu <- FindClusters(seu)

markers <- FindAllMarkers(seu, test.use = "roc", only.pos = TRUE)

# Classify each cluster as human/mouse/mixed based on top marker gene symbols
# (requires a species-annotated feature list, e.g. gene symbol prefix or
# a combined human+mouse reference where features are tagged)
classify_cluster <- function(cluster_markers, human_genes, mouse_genes, top_n = 20) {
  top <- head(cluster_markers[order(-cluster_markers$myAUC), ], top_n)
  n_human <- sum(top$gene %in% human_genes)
  n_mouse <- sum(top$gene %in% mouse_genes)
  if (n_human > n_mouse) "human" else if (n_mouse > n_human) "mouse" else "mixed"
}

human_genes <- readRDS("data/scrnaseq/human_gene_symbols.rds")
mouse_genes <- readRDS("data/scrnaseq/mouse_gene_symbols.rds")

cluster_calls <- sapply(split(markers, markers$cluster), classify_cluster,
                         human_genes = human_genes, mouse_genes = mouse_genes)

seu$species_call <- cluster_calls[as.character(seu$seurat_clusters)]
seu <- subset(seu, species_call != "mixed")

saveRDS(seu, "results/scrnaseq/pdx_species_classified.rds")
write.csv(as.data.frame(cluster_calls), "results/scrnaseq/cluster_species_calls.csv")
