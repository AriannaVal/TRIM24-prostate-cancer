# GSEA / ORA on ranked gene lists
# Mirrors: "Gene-Set Enrichment Analysis (GSEA)"
# clusterProfiler v4.2.2, eps = 1e-50, FDR < 0.05
# Significance transform for plots: -10*log10(p.adjust), FDR threshold line at x = 13.01

suppressMessages({
  library(clusterProfiler)
  library(msigdbr)
  library(dplyr)
})

de_file <- "results/rnaseq/deseq2/differential_expression.csv"
out_dir <- "results/rnaseq/gsea"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

de <- read.csv(de_file)
de <- de[!is.na(de$log2FoldChange), ]

ranked <- setNames(de$log2FoldChange, de$gene)
ranked <- sort(ranked, decreasing = TRUE)

# Hallmark gene sets (category "H"); swap category/subcategory for C2/C5/AR-NE score sets
msig_h <- msigdbr(species = "Homo sapiens", category = "H")
term2gene <- msig_h[, c("gs_name", "gene_symbol")]

gsea_res <- GSEA(
  geneList = ranked,
  TERM2GENE = term2gene,
  pvalueCutoff = 1,      # filter on p.adjust downstream
  eps = 1e-50
)

gsea_df <- as.data.frame(gsea_res)
gsea_df <- gsea_df %>%
  mutate(neg_log10_padj_x10 = -10 * log10(p.adjust)) %>%
  filter(p.adjust < 0.05)

write.csv(gsea_df, file.path(out_dir, "gsea_hallmark_results.csv"), row.names = FALSE)

message("GSEA complete. ", nrow(gsea_df), " significant gene sets (FDR < 0.05).")
