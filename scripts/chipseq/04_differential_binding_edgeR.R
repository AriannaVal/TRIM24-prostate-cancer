# -----------------------------------------------------------------------------
# Differential binding and gene-set enrichment in ChIP-seq
#
# Reads from the de-duplicated alignments are quantified over the hg38 gene
# annotation with featureCounts (single-end, no multi-mapping reads), then
# compared with edgeR: TMM normalisation, dispersion estimation, quasi-likelihood
# F-test. Regions are ranked by log2 fold change and tested against the hallmark
# collection with fgsea.
#
# Comparisons (LuCaP-147 xenograft, H3K27ac and TRIM24):
#   HS  = hormone-sensitive
#   CR  = castration-resistant
#   RG  = regrowth after treatment
#   T   = treated (dTRIM24)
#
# Input: a sample sheet with columns sample, mark, condition, bam
# -----------------------------------------------------------------------------

library(Rsubread)
library(edgeR)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(msigdbr)
library(fgsea)
library(dplyr)
library(ggplot2)
library(ggrepel)

## Paths -----------------------------------------------------------------------
sample_sheet <- "data/chipseq/lucap147_samplesheet.csv"
outdir       <- "results/chipseq/differential_binding"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

samples <- read.csv(sample_sheet, stringsAsFactors = FALSE)

## Hallmark gene sets ----------------------------------------------------------
m_df <- msigdbr(species = "Homo sapiens", category = "H")
hallmark_sets <- split(x = m_df$gene_symbol, f = m_df$gs_name)

## Comparisons -----------------------------------------------------------------
# each entry selects the samples of one mark and defines the contrast; with two
# groups the design is ~conditions and the second coefficient is tested, with
# three groups the design is ~0 + conditions and an explicit contrast is used
comparisons <- list(
  TRIM24_CRvsHS  = list(mark = "TRIM24",  groups = c("lucap147", "lucap147CR")),
  H3K27ac_CRvsHS = list(mark = "H3K27ac", groups = c("lucap147", "lucap147CR")),
  H3K27ac_RGvsCR = list(mark = "H3K27ac",
                        groups = c("lucap147", "lucap147CR", "lucap147RG"),
                        contrast = c(0, -1, 1)),
  H3K27ac_RGvsHS = list(mark = "H3K27ac",
                        groups = c("lucap147", "lucap147CR", "lucap147RG"),
                        contrast = c(-1, 0, 1)),
  H3K27ac_TvsCR  = list(mark = "H3K27ac",
                        groups = c("lucap147", "lucap147CR", "lucap147T"),
                        contrast = c(0, -1, 1)),
  H3K27ac_TvsHS  = list(mark = "H3K27ac",
                        groups = c("lucap147", "lucap147CR", "lucap147T"),
                        contrast = c(-1, 0, 1))
)

## Differential binding --------------------------------------------------------
differential_binding <- function(bam_files, conditions, contrast = NULL) {
  counts_obj <- featureCounts(files = bam_files,
                              isPairedEnd = FALSE,
                              annot.inbuilt = "hg38",
                              countMultiMappingReads = FALSE,
                              fraction = TRUE,
                              strandSpecific = 0)
  counts <- counts_obj$counts
  rownames(counts) <- counts_obj$annotation$GeneID

  y <- DGEList(counts = counts, group = conditions)
  y <- calcNormFactors(y)

  if (is.null(contrast)) {
    design <- model.matrix(~conditions)
    y <- estimateDisp(y, design)
    qlf <- glmQLFTest(glmQLFit(y, design), coef = 2)
  } else {
    design <- model.matrix(~0 + conditions)
    y <- estimateDisp(y, design)
    qlf <- glmQLFTest(glmQLFit(y, design), contrast = contrast)
  }

  res <- topTags(qlf, n = Inf)$table
  res$GeneSymbol <- mapIds(org.Hs.eg.db, keys = rownames(res), column = "SYMBOL",
                           keytype = "ENTREZID", multiVals = "first")
  res %>% dplyr::filter(!is.na(GeneSymbol), GeneSymbol != "")
}

## Enrichment ------------------------------------------------------------------
rank_genes <- function(res) {
  ranks <- res$logFC
  names(ranks) <- res$GeneSymbol
  # a symbol can appear more than once: keep the strongest effect
  ranks <- tapply(ranks, names(ranks), function(x) x[which.max(abs(x))])
  sort(ranks, decreasing = TRUE)
}

plot_fgsea_dot <- function(fgsea_res, padj_cutoff = 0.07, n = 50) {
  top <- fgsea_res %>%
    dplyr::filter(!is.na(padj), padj < padj_cutoff) %>%
    dplyr::arrange(padj) %>%
    dplyr::slice_head(n = n) %>%
    dplyr::mutate(pathway = factor(pathway, levels = rev(unique(pathway))),
                  mlog10 = pmin(-log10(padj), 50))

  ggplot(top, aes(x = NES, y = pathway)) +
    geom_point(aes(color = padj, size = mlog10)) +
    scale_color_gradient(low = "grey80", high = "purple", trans = "reverse",
                         name = "Adjusted P-value") +
    scale_size_continuous(range = c(2, 10), name = "-log10(padj)") +
    theme_bw() +
    theme(axis.text.y = element_text(size = 10)) +
    labs(x = "Normalized Enrichment Score (NES)", y = "Pathway")
}

plot_volcano <- function(res, label_genes = NULL, fdr_cutoff = 0.05) {
  volcano_data <- res %>%
    dplyr::mutate(Significant = FDR < fdr_cutoff,
                  negLog10P = -log10(FDR),
                  SigDir = dplyr::case_when(
                    !Significant ~ "Not significant",
                    logFC < 0    ~ "Significant (logFC < 0)",
                    TRUE         ~ "Significant (logFC > 0)"))

  to_label <- if (is.null(label_genes)) {
    dplyr::filter(volcano_data, Significant)
  } else {
    dplyr::filter(volcano_data, GeneSymbol %in% label_genes)
  }

  ggplot(volcano_data, aes(x = logFC, y = negLog10P)) +
    geom_point(aes(color = SigDir), alpha = 0.8) +
    geom_text_repel(data = to_label, aes(label = GeneSymbol), size = 4,
                    box.padding = 0.8, point.padding = 0.6, force = 3,
                    max.overlaps = Inf, min.segment.length = 0,
                    segment.color = "grey50", segment.size = 0.4) +
    scale_color_manual(values = c("Not significant" = "grey50",
                                  "Significant (logFC < 0)" = "darkblue",
                                  "Significant (logFC > 0)" = "firebrick"),
                       name = "Status") +
    theme_bw(base_size = 14) +
    labs(x = "log2 Fold Change", y = "-log10(FDR)") +
    geom_hline(yintercept = -log10(fdr_cutoff), linetype = "dashed") +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed")
}

# genes highlighted in the regrowth vs castration-resistant volcano
genes_to_label <- c("ARID5B", "RNF43", "F12", "HOXB13", "MYC", "FIRRE",
                    "MFHAS1", "LMO4", "H3C3", "GAS1", "MIPOL1", "PKDCC",
                    "PACERR", "NETO1-DT", "RTKN2")

## Run -------------------------------------------------------------------------
set.seed(1)

for (name in names(comparisons)) {
  cmp <- comparisons[[name]]

  sel <- samples[samples$mark == cmp$mark & samples$condition %in% cmp$groups, ]
  sel <- sel[order(factor(sel$condition, levels = cmp$groups)), ]
  conditions <- factor(sel$condition, levels = cmp$groups)

  res <- differential_binding(sel$bam, conditions, contrast = cmp$contrast)
  write.csv(res, file.path(outdir, paste0("differential_binding_", name, ".csv")))

  fgsea_res <- fgsea(pathways = hallmark_sets, stats = rank_genes(res),
                     minSize = 15, maxSize = 500, nperm = 10000)
  fgsea_res <- fgsea_res[order(fgsea_res$padj), ]
  write.csv(fgsea_res[, c("pathway", "pval", "padj", "ES", "NES", "size")],
            file.path(outdir, paste0("fgsea_hallmark_", name, ".csv")),
            row.names = FALSE)

  ggsave(file.path(outdir, paste0("fgsea_dotplot_", name, ".pdf")),
         plot_fgsea_dot(fgsea_res), width = 9, height = 7)

  labels <- if (name == "H3K27ac_RGvsCR") genes_to_label else NULL
  ggsave(file.path(outdir, paste0("volcano_", name, ".pdf")),
         plot_volcano(res, label_genes = labels), width = 10, height = 5)
}
