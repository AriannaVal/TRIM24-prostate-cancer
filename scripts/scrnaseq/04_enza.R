# -----------------------------------------------------------------------------
# LNCaP residual disease under enzalutamide: control vs ENZA
#
# Runs the shared pipeline (00_pipeline.R) and splits the object into the human
# tumour and the mouse stromal compartment.
# -----------------------------------------------------------------------------

source("scripts/scrnaseq/00_pipeline.R")

h5_dir <- "data/scrnaseq/enza"
outdir <- "results/scrnaseq/enza"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## Samples ---------------------------------------------------------------------
raw     <- read_hybrid_10x(h5_dir)
samples <- build_samples(raw)

enza.merge <- merge(samples$lncap.ctrl, samples$lncap.enza,
                    add.cell.ids = c("ctrl", "enza"))

## Filtering -------------------------------------------------------------------
sce_filtered <- remove_outliers(enza.merge)
dbl          <- find_doublets(sce_filtered)

enza.merge_final <- process_object(
  dbl$object, dbl$doublets,
  ident_levels = c("lncap.ctrl", "lncap.enza")
)

## Clustering ------------------------------------------------------------------
clustree(enza.merge_final, prefix = "RNA_snn_res.")
Idents(enza.merge_final) <- "RNA_snn_res.0.1"

DimPlot(enza.merge_final, reduction = "umap", label = TRUE, label.size = 6,
        split.by = "orig.ident", pt.size = 0.5)

## Species assignment ----------------------------------------------------------
markers_roc <- cluster_markers_roc(enza.merge_final)

compartments <- split_species(
  enza.merge_final,
  human_clusters = c(3),
  mouse_clusters = c(0, 1, 2, 4, 5, 6)
)
hs.enza <- compartments$human
mm.enza <- compartments$mouse

saveRDS(hs.enza, file.path(outdir, "enza_human.rds"))
saveRDS(mm.enza, file.path(outdir, "enza_mouse.rds"))
