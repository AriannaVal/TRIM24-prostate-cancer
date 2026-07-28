# Nearest Template Prediction (NTP) subtype classification + radar plots
# Mirrors: "Radar Plots"
# CMScaller-style NTP (ntp function), 10,000 permutations
# Subtypes: AR, Stem Cell-Like (SCL), Neuroendocrine (NE), WNT

suppressMessages({
  library(CMScaller)   # provides ntp()
  library(fmsb)         # radar/spider chart
  library(ggplot2)
})

expr <- read.csv("data/rnaseq/lncap_lucap147_vst_expression.csv", row.names = 1)
templates <- read.csv("data/signatures/subtype_templates_AR_SCL_NE_WNT.csv")
# expected columns: probe (gene symbol), class (AR/SCL/NE/WNT)

ntp_res <- ntp(emat = expr, templates = templates, nPerm = 10000, doPlot = FALSE)

# Convert distance to similarity score (1 - distance) per subtype
similarity <- 1 - ntp_res$distances  # samples x subtypes matrix, if returned by ntp()

sample_meta <- read.csv("data/rnaseq/sample_condition_metadata.csv")  # sample, condition
sim_df <- merge(data.frame(sample = rownames(similarity), similarity), sample_meta, by = "sample")

# One-way ANOVA per subtype axis across conditions
subtypes <- c("AR", "SCL", "NE", "WNT")
anova_pvals <- sapply(subtypes, function(s) {
  fit <- aov(reformulate("condition", response = s), data = sim_df)
  summary(fit)[[1]][["Pr(>F)"]][1]
})
names(anova_pvals) <- subtypes
write.csv(data.frame(subtype = names(anova_pvals), p_value = anova_pvals),
          "results/clinical/ntp_anova_pvalues.csv", row.names = FALSE)

# Radar plot per condition, mean similarity score, subtypes with p < 0.05 flagged with '*'
radar_data <- aggregate(sim_df[, subtypes], by = list(condition = sim_df$condition), FUN = mean)
radar_matrix <- rbind(rep(1, length(subtypes)), rep(0, length(subtypes)),
                      radar_data[, subtypes])
rownames(radar_matrix) <- c("max", "min", radar_data$condition)

pdf("results/clinical/radar_plot_ntp_subtypes.pdf", width = 7, height = 7)
labels <- ifelse(anova_pvals < 0.05, paste0(subtypes, " *"), subtypes)
radarchart(radar_matrix, vlabels = labels, pcol = seq_along(radar_data$condition) + 1)
legend("topright", legend = radar_data$condition, col = seq_along(radar_data$condition) + 1, lty = 1)
dev.off()
