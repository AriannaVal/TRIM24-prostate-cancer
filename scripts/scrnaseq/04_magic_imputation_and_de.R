# Dropout imputation (MAGIC) + differential expression (MAST) + module scoring
# Mirrors: "Dealing with Dropout Events", "Differential Expression Analysis and
# Gene-Set Enrichment", "Identification of Cell Cycle Phase", "Pathway Scoring
# and Fold-Change Computation"
# RMagic v2.0.3; clustering/cell-state calls use the NON-imputed matrix

suppressMessages({
  library(Seurat)
  library(Rmagic)
  library(MAST)
})

seu <- readRDS("results/scrnaseq/integrated_seurat.rds")

# 1. MAGIC imputation (feature-level visualization only; not used for clustering)
magic_input <- t(as.matrix(GetAssayData(seu, assay = "RNA", slot = "data")))
magic_out <- magic(magic_input)
seu[["MAGIC_RNA"]] <- CreateAssayObject(counts = t(as.matrix(magic_out$result)))

# 2. Differential expression with MAST hurdle model (non-imputed data)
Idents(seu) <- "condition"  # e.g., regrowth vs. pre-castration
de_mast <- FindMarkers(seu, ident.1 = "regrowth", ident.2 = "pre_castration",
                        test.use = "MAST", assay = "RNA")
write.csv(de_mast, "results/scrnaseq/de_mast_regrowth_vs_precastration.csv")

# 3. Progression signature: top 200 genes by log2FC from the MAST DE result
progression_signature <- rownames(de_mast[order(-de_mast$avg_log2FC), ])[1:200]
writeLines(progression_signature, "results/scrnaseq/progression_signature_top200.txt")

# 4. Cell cycle scoring
s_genes   <- Seurat::cc.genes$s.genes
g2m_genes <- Seurat::cc.genes$g2m.genes
seu <- CellCycleScoring(seu, s.features = s_genes, g2m.features = g2m_genes)

# 5. Pathway module scoring (on MAGIC-imputed values) + fold-change annotation
gene_set <- readLines("data/scrnaseq/gene_set_of_interest.txt")
seu <- AddModuleScore(seu, features = list(gene_set), assay = "MAGIC_RNA", name = "PathwayScore")

scores <- seu$PathwayScore1
offset <- abs(min(scores)) + 1e-5
scores_pos <- scores + offset
median_by_group <- tapply(scores_pos, seu$condition, median)
fold_changes <- outer(median_by_group, median_by_group, "/")

write.csv(fold_changes, "results/scrnaseq/pathway_score_fold_changes.csv")
saveRDS(seu, "results/scrnaseq/seurat_scored.rds")
