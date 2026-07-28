# TRIM24 activity signature scoring via ssGSEA
# Mirrors: "TRIM24 activity signature" and "Survival Analysis"
# 21-gene TRIM24 target signature from Groner et al., Cancer Cell 2016
# GSVA (R 4.3), ssGSEA method

suppressMessages(library(GSVA))

expr <- read.csv("data/clinical/SU2C_FPKM_matrix.csv", row.names = 1)  # genes x samples
expr_mat <- as.matrix(expr)

trim24_signature <- readLines("data/signatures/trim24_groner_2016_21genes.txt")

gsva_par <- ssgseaParam(expr_mat, list(TRIM24_signature = trim24_signature))
ssgsea_scores <- gsva(gsva_par)

scores_df <- data.frame(sample = colnames(ssgsea_scores),
                         TRIM24_ssGSEA = as.numeric(ssgsea_scores["TRIM24_signature", ]))

write.csv(scores_df, "results/clinical/trim24_ssgsea_scores.csv", row.names = FALSE)
