# -----------------------------------------------------------------------------
# Downstream analysis of the human tumour compartment
#
# For each experiment processed by the per-experiment scripts:
#   - gene annotation (Ensembl -> symbol / Entrez)
#   - MAGIC imputation, used for feature-level visualisation only
#   - module scores for the hallmark pathways followed in the paper and for the
#     progression signature
#   - cell-cycle scoring
#   - enrichment of the progression signature with escape
#   - differential expression between conditions (MAST)
#
# Clustering and cell-state assignments always use the non-imputed RNA assay;
# imputed values are used for plotting and for the signature module scores, as
# described in the Methods.
# -----------------------------------------------------------------------------

library(Seurat)
library(Rmagic)
library(escape)
library(dittoSeq)
library(msigdbr)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(RColorBrewer)
library(ggplot2)

## Datasets and contrasts ------------------------------------------------------
datasets <- list(
  residual  = list(file = "results/scrnaseq/residual/residual_human.rds",
                   ident.1 = "dTRIM24",      ident.2 = "vehicle_dTRIM"),
  regrowth  = list(file = "results/scrnaseq/regrowth/regrowth_human.rds",
                   ident.1 = "lncap_dt1",    ident.2 = "VH_dTRIM"),
  knockdown = list(file = "results/scrnaseq/knockdown/knockdown_human.rds",
                   ident.1 = "shTRIM24_254", ident.2 = "shSCR"),
  enza      = list(file = "results/scrnaseq/enza/enza_human.rds",
                   ident.1 = "lncap.enza",   ident.2 = "lncap.ctrl")
)

# progression signature (top 200 genes, regrowth vs pre-castration), see
# 07_progression_signature.R
sig_regVSpre <- readLines("results/scrnaseq/progression_signature.txt")

outdir <- "results/scrnaseq/scored"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## Helpers ---------------------------------------------------------------------
# Ensembl IDs are used throughout, so every table is annotated on the fly
annotate_genes <- function(ids, orgdb) {
  data.frame(
    SYMBOL = mapIds(orgdb, keys = ids, column = "SYMBOL",
                    keytype = "ENSEMBL", multiVals = "first"),
    ENTREZ = mapIds(orgdb, keys = ids, column = "ENTREZID",
                    keytype = "ENSEMBL", multiVals = "first"),
    NAME   = mapIds(orgdb, keys = ids, column = "GENENAME",
                    keytype = "ENSEMBL", multiVals = "first")
  )
}

# hallmark gene sets, with Ensembl identifiers to match the count matrices
hallmark_sets_ensembl <- function() {
  h <- msigdbr(species = "Homo sapiens", category = "H")
  split(h$ensembl_gene, h$gs_name)
}

# MAST differential expression, annotated and de-duplicated by gene symbol
de_conditions <- function(seu, ident.1, ident.2, gene_annot) {
  Idents(seu) <- seu$orig.ident
  res <- FindMarkers(seu, ident.1 = ident.1, ident.2 = ident.2,
                     test.use = "MAST", logfc.threshold = 0, verbose = TRUE)
  res <- data.frame(res, stringsAsFactors = FALSE)
  res$SYMBOL <- gene_annot[rownames(res), "SYMBOL"]
  res$ENTREZ <- gene_annot[rownames(res), "ENTREZ"]
  res <- res[!is.na(res$ENTREZ) & !duplicated(res$ENTREZ), ]
  res <- res[!is.na(res$SYMBOL) & !duplicated(res$SYMBOL), ]
  res[order(res$avg_log2FC, decreasing = TRUE), ]
}

H <- hallmark_sets_ensembl()

# pathways followed throughout the paper
hallmarks_of_interest <- c("HALLMARK_ANDROGEN_RESPONSE",
                           "HALLMARK_MTORC1_SIGNALING",
                           "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
                           "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
                           "HALLMARK_TGF_BETA_SIGNALING")

## Per-dataset analysis --------------------------------------------------------
for (dataset in names(datasets)) {
  cfg <- datasets[[dataset]]
  seu <- readRDS(cfg$file)

  gene_annot_hs <- annotate_genes(rownames(seu), org.Hs.eg.db)

  # imputed assay for visualisation and signature scoring
  seu <- Rmagic::magic(seu)

  # hallmark module scores, computed on the non-imputed assay
  for (hm in hallmarks_of_interest) {
    seu <- AddModuleScore(seu, list(H[[hm]]), assay = "RNA",
                          name = hm, seed = 1, search = FALSE)
  }
  # progression signature, on the imputed assay
  seu <- AddModuleScore(seu, list(sig_regVSpre), assay = "MAGIC_RNA",
                        name = "sig_regVSpre", seed = 1, search = FALSE)

  # cell cycle phases; the Seurat marker lists are symbols, the object uses
  # Ensembl IDs
  s.genes   <- rownames(gene_annot_hs)[gene_annot_hs$SYMBOL %in% cc.genes$s.genes]
  g2m.genes <- rownames(gene_annot_hs)[gene_annot_hs$SYMBOL %in% cc.genes$g2m.genes]
  seu <- CellCycleScoring(seu, s.features = s.genes, g2m.features = g2m.genes,
                          set.ident = FALSE)

  ggsave(file.path(outdir, paste0("cellcycle_", dataset, ".pdf")),
         DimPlot(seu, group.by = "Phase", split.by = "orig.ident"),
         width = 6, height = 3)

  ggsave(file.path(outdir, paste0("progression_signature_", dataset, ".pdf")),
         FeaturePlot(seu, features = "sig_regVSpre1", split.by = "orig.ident",
                     keep.scale = "all", pt.size = 0.2, order = TRUE,
                     cols = rev(brewer.pal(n = 11, name = "RdBu"))) +
           theme(legend.position = "right"),
         width = 7, height = 3)

  # enrichment of the progression signature, per cell
  ES <- enrichIt(obj = seu, gene.sets = list(progression_sig = sig_regVSpre),
                 groups = 1000)
  seu <- AddMetaData(seu, ES)

  ggsave(file.path(outdir, paste0("progression_enrichment_", dataset, ".pdf")),
         multi_dittoPlot(seu, vars = "progression_sig", group.by = "orig.ident",
                         plots = c("jitter", "vlnplot", "boxplot"),
                         ylab = "Enrichment Scores",
                         theme = theme_classic()),
         width = 6, height = 4)

  ES2 <- data.frame(seu[[]], cluster = Idents(seu))
  ggsave(file.path(outdir, paste0("progression_ridge_", dataset, ".pdf")),
         ridgeEnrichment(ES2, gene.set = "progression_sig", group = "cluster",
                         add.rug = FALSE),
         width = 7, height = 5)

  # differential expression between the two conditions
  de <- de_conditions(seu, cfg$ident.1, cfg$ident.2, gene_annot_hs)
  write.csv(de, file.path(outdir, paste0("de_", dataset, ".csv")))

  saveRDS(seu, file.path(outdir, paste0(dataset, "_human_scored.rds")))
}
