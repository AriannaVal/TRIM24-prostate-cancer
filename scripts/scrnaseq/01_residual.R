# -----------------------------------------------------------------------------
# LNCaP residual disease, 3 weeks post-castration: vehicle vs dTRIM24
#
# Runs the shared pipeline (00_pipeline.R) and splits the object into the human
# tumour and the mouse stromal compartment.
# -----------------------------------------------------------------------------

source("scripts/scrnaseq/00_pipeline.R")

h5_dir   <- "data/scrnaseq/residual"
outdir   <- "results/scrnaseq/residual"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## Samples ---------------------------------------------------------------------
raw     <- read_hybrid_10x(h5_dir)
samples <- build_samples(raw)

residual.merge <- merge(samples$vehicle_dTRIM, samples$dTRIM24,
                        add.cell.ids = c("vehicle", "dTRIM15"))

## Filtering -------------------------------------------------------------------
sce_filtered <- remove_outliers(residual.merge)
dbl          <- find_doublets(sce_filtered)

residual.merge_final <- process_object(
  dbl$object, dbl$doublets,
  ident_levels = c("vehicle_dTRIM", "dTRIM24")
)

## Clustering ------------------------------------------------------------------
# resolution chosen with clustree, see Methods
clustree(residual.merge_final, prefix = "RNA_snn_res.")
Idents(residual.merge_final) <- "RNA_snn_res.0.4"

DimPlot(residual.merge_final, reduction = "umap", label = TRUE, label.size = 6,
        split.by = "orig.ident", pt.size = 0.5)

## Species assignment ----------------------------------------------------------
# cluster markers (ROC) are inspected to tell the human from the mouse clusters
markers_roc <- cluster_markers_roc(residual.merge_final)

compartments <- split_species(
  residual.merge_final,
  human_clusters = c(2, 5, 7, 9, 11),
  mouse_clusters = c(0, 1, 3, 4, 6, 8, 10, 12)
)
hs.residual <- compartments$human
mm.residual <- compartments$mouse

saveRDS(hs.residual, file.path(outdir, "residual_human.rds"))
saveRDS(mm.residual, file.path(outdir, "residual_mouse.rds"))
