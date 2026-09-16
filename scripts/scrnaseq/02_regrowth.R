# -----------------------------------------------------------------------------
# LNCaP tumours at relapse (regrowth): vehicle vs dTRIM24-1
#
# Runs the shared pipeline (00_pipeline.R) and splits the object into the human
# tumour and the mouse stromal compartment.
# -----------------------------------------------------------------------------

source("scripts/scrnaseq/00_pipeline.R")

h5_dir <- "data/scrnaseq/regrowth"
outdir <- "results/scrnaseq/regrowth"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## Samples ---------------------------------------------------------------------
raw     <- read_hybrid_10x(h5_dir)
samples <- build_samples(raw)

regrowth.merge <- merge(samples$VH_dTRIM, samples$lncap_dt1,
                        add.cell.ids = c("vehicle", "dTRIM15"))

## Filtering -------------------------------------------------------------------
sce_filtered <- remove_outliers(regrowth.merge)
dbl          <- find_doublets(sce_filtered)

regrowth.merge_final <- process_object(
  dbl$object, dbl$doublets,
  ident_levels = c("VH_dTRIM", "lncap_dt1")
)

## Clustering ------------------------------------------------------------------
clustree(regrowth.merge_final, prefix = "RNA_snn_res.")
Idents(regrowth.merge_final) <- "RNA_snn_res.0.7"

DimPlot(regrowth.merge_final, reduction = "umap", label = TRUE, label.size = 6,
        split.by = "orig.ident", pt.size = 0.5)

## Species assignment ----------------------------------------------------------
markers_roc <- cluster_markers_roc(regrowth.merge_final)

compartments <- split_species(
  regrowth.merge_final,
  human_clusters = c(0, 1, 3, 4, 5, 6, 7, 8, 9, 16),
  mouse_clusters = c(2, 10, 11, 12, 13, 14, 15, 17)
)
hs.regrowth <- compartments$human
mm.regrowth <- compartments$mouse

saveRDS(hs.regrowth, file.path(outdir, "regrowth_human.rds"))
saveRDS(mm.regrowth, file.path(outdir, "regrowth_mouse.rds"))
