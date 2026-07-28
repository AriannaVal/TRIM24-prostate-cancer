# TRIM24 signature vs. copy-number alterations, "leave-half-out" resampling
# Mirrors: "Correlation Analysis Between TRIM24 Signature and Copy Number Alterations"
# CN states: -2 (homozygous del) to +2 (high amplification); 10 subsamples
# without replacement per cohort; genes with <5 CN events excluded; FDR correction

suppressMessages(library(ggplot2))

cn_matrix <- read.csv("data/clinical/copy_number_matrix.csv", row.names = 1)  # genes x samples, -2..+2
signature_scores <- read.csv("results/clinical/trim24_ssgsea_scores.csv")
sample_stage <- read.csv("data/clinical/sample_disease_stage.csv")

leave_half_out_correlation <- function(stage_label, n_reps = 10, min_events = 5) {
  samples <- sample_stage$sample[sample_stage$stage == stage_label]
  cn_sub <- cn_matrix[, colnames(cn_matrix) %in% samples, drop = FALSE]
  scores_sub <- signature_scores[match(colnames(cn_sub), signature_scores$sample), ]

  # exclude genes with fewer than 5 homdel or high-amp events
  has_events <- rowSums(cn_sub == -2) >= min_events | rowSums(cn_sub == 2) >= min_events
  genes_keep <- rownames(cn_sub)[has_events]

  all_reps <- lapply(seq_len(n_reps), function(i) {
    half_idx <- sample(seq_len(ncol(cn_sub)), size = floor(ncol(cn_sub) / 2))
    cn_half <- cn_sub[genes_keep, half_idx, drop = FALSE]
    score_half <- scores_sub$TRIM24_ssGSEA[half_idx]

    res <- t(sapply(genes_keep, function(g) {
      test <- cor.test(as.numeric(cn_half[g, ]), score_half, method = "pearson")
      c(r = unname(test$estimate), p = test$p.value)
    }))
    data.frame(gene = genes_keep, rep = i, r = res[, "r"], p = res[, "p"])
  })

  combined <- do.call(rbind, all_reps)
  averaged <- aggregate(cbind(r, p) ~ gene, data = combined, FUN = mean)
  averaged$fdr <- p.adjust(averaged$p, method = "BH")
  averaged$stage <- stage_label
  averaged
}

res_primary  <- leave_half_out_correlation("primary")
res_advanced <- leave_half_out_correlation("advanced")

results_all <- rbind(res_primary, res_advanced)
write.csv(results_all, "results/clinical/cna_correlation_results.csv", row.names = FALSE)

# Volcano-style scatter, highlighting genes of interest
highlight_genes <- c("MYC", "PTEN", "TP53", "RB1")
results_all$highlight <- results_all$gene %in% highlight_genes

p <- ggplot(results_all, aes(x = r, y = -log10(p), color = highlight)) +
  geom_point(alpha = 0.6) +
  geom_text(data = subset(results_all, highlight), aes(label = gene), vjust = -1) +
  facet_wrap(~stage) +
  scale_color_manual(values = c("grey60", "firebrick")) +
  theme_bw() +
  labs(x = "Pearson r (CNA vs. TRIM24 signature)", y = "-log10(p-value)")

ggsave("results/clinical/cna_correlation_scatter.pdf", plot = p, width = 10, height = 5)
