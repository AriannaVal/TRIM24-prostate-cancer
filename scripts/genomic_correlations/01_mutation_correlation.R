# TRIM24 signature vs. somatic mutation status
# Mirrors: "Correlation Analysis Between TRIM24 Signature and Mutation"
# Coding/splice-altering mutations only; binary gene-by-sample matrix;
# Wilcoxon rank-sum + point-biserial/Pearson/Spearman; genes with <5 mutated
# samples per cohort excluded; FDR correction; stratified by primary vs. advanced

suppressMessages({
  library(dplyr)
  library(ltm)   # biserial.cor
})

mutation_matrix <- read.csv("data/clinical/mutation_matrix_binary.csv", row.names = 1) # genes x samples, 0/1
signature_scores <- read.csv("results/clinical/trim24_ssgsea_scores.csv")
sample_stage <- read.csv("data/clinical/sample_disease_stage.csv")  # sample, stage (primary/advanced)

run_correlation_analysis <- function(stage_label, min_mutated = 5) {
  samples <- sample_stage$sample[sample_stage$stage == stage_label]
  mut_sub <- mutation_matrix[, colnames(mutation_matrix) %in% samples, drop = FALSE]
  scores_sub <- signature_scores[signature_scores$sample %in% samples, ]
  scores_sub <- scores_sub[match(colnames(mut_sub), scores_sub$sample), ]

  genes_keep <- rownames(mut_sub)[rowSums(mut_sub) >= min_mutated]

  results <- lapply(genes_keep, function(gene) {
    mut_status <- as.numeric(mut_sub[gene, ])
    score <- scores_sub$TRIM24_ssGSEA

    wilcox_p <- wilcox.test(score ~ mut_status)$p.value
    pb_cor   <- suppressWarnings(biserial.cor(score, mut_status, use = "complete.obs"))
    pearson  <- cor.test(score, mut_status, method = "pearson")
    spearman <- cor.test(score, mut_status, method = "spearman")

    data.frame(gene = gene, stage = stage_label,
               wilcox_p = wilcox_p,
               point_biserial = pb_cor,
               pearson_r = pearson$estimate, pearson_p = pearson$p.value,
               spearman_rho = spearman$estimate, spearman_p = spearman$p.value)
  })

  out <- bind_rows(results)
  out$wilcox_fdr <- p.adjust(out$wilcox_p, method = "BH")
  out[order(out$wilcox_fdr), ]
}

res_primary  <- run_correlation_analysis("primary")
res_advanced <- run_correlation_analysis("advanced")

write.csv(res_primary,  "results/clinical/mutation_correlation_primary.csv", row.names = FALSE)
write.csv(res_advanced, "results/clinical/mutation_correlation_advanced.csv", row.names = FALSE)
