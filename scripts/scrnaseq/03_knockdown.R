# -----------------------------------------------------------------------------
# LNCaP residual disease with TRIM24 knockdown: shSCR vs shTRIM24-254/-589
#
# Runs the shared pipeline (00_pipeline.R) and splits the object into the human
# tumour and the mouse stromal compartment.
# -----------------------------------------------------------------------------

source("scripts/scrnaseq/00_pipeline.R")

h5_dir <- "data/scrnaseq/knockdown"
outdir <- "results/scrnaseq/knockdown"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## Samples ---------------------------------------------------------------------
raw     <- read_hybrid_10x(h5_dir)
samples <- build_samples(raw)

kd.merge <- merge(samples$shSCR,
                  c(samples$shTRIM24_254, samples$shTRIM24_589),
                  add.cell.ids = c("SCR", "sh254", "sh589"))

## Filtering -------------------------------------------------------------------
sce_filtered <- remove_outliers(kd.merge)
dbl          <- find_doublets(sce_filtered)

kd.merge_final <- process_object(dbl$object, dbl$doublets)

## Clustering ------------------------------------------------------------------
clustree(kd.merge_final, prefix = "RNA_snn_res.")
Idents(kd.merge_final) <- "RNA_snn_res.0.6"

DimPlot(kd.merge_final, reduction = "umap", label = TRUE, label.size = 6,
        split.by = "orig.ident", pt.size = 0.5)

## Species assignment ----------------------------------------------------------
markers_roc <- cluster_markers_roc(kd.merge_final)

compartments <- split_species(
  kd.merge_final,
  human_clusters = c(2, 3, 5, 6, 7, 8, 9, 11, 16, 17),
  mouse_clusters = c(4, 10, 12, 13)
)
seu_human.kd <- compartments$human
seu_mouse.kd <- compartments$mouse

saveRDS(seu_human.kd, file.path(outdir, "knockdown_human.rds"))
saveRDS(seu_mouse.kd, file.path(outdir, "knockdown_mouse.rds"))
