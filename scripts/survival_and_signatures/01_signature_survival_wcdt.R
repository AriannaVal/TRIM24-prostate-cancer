# -----------------------------------------------------------------------------
# TRIM24 activity signature and overall survival in the WCDT/SU2C CRPC cohort
#
# Produces: Supplementary Fig. 1G, H  (survival and multivariable Cox model)
#           Supplementary Fig. 8C, D  (survival in ARPI-naive and ARPI-exposed
#                                      patients)
#
# The 21-gene TRIM24 activity signature (Groner et al., Cancer Cell 2016) is
# scored by ssGSEA on FPKM expression values; patients are stratified by the
# upper quartile of the score and compared by log-rank test and multivariable
# Cox regression.
#
# Inputs (see paths below):
#   - clinical table of the SU2C/WCDT 2019 cohort (cBioPortal export)
#   - polyA FPKM expression matrix of the same cohort
#   - table of AR / TP53 / RB1 / PTEN alteration status per sample
# -----------------------------------------------------------------------------

library(GSVA)
library(survival)
library(survminer)

## Paths -----------------------------------------------------------------------
data_dir  <- "data/clinical"
clin_file <- file.path(data_dir, "prad_su2c_2019_clinical_data_LAST.txt")
expr_file <- file.path(data_dir, "data_mrna_seq_fpkm_polya.txt")
alt_file  <- file.path(data_dir, "su2c_ar-p53_rb1.txt")

## TRIM24 activity signature ---------------------------------------------------
t24 <- list()
t24$trim_sig <- c("TPX2", "RRM2", "RACGAP1", "PRC1", "CCNB1", "BUB1B", "PBK",
                  "NUF2", "TTK", "C4orf46", "CENPH", "AURKB", "CDC25C", "CDCA3",
                  "DBF4", "ACBD5", "RAD51C", "HMGB2", "MYBL1", "HOPX", "DGKH")

## Clinical data ---------------------------------------------------------------
su2c_cdata <- read.table(clin_file, header = TRUE)
su2c_cdata <- su2c_cdata[which(!is.na(su2c_cdata$Overall_Survival_Status)), ]

## Expression data -------------------------------------------------------------
su2c_mrna <- read.table(expr_file, header = TRUE, check.names = FALSE)
su2c_mrna <- su2c_mrna[which(!duplicated(su2c_mrna$Hugo_Symbol)), ]
rownames(su2c_mrna) <- su2c_mrna$Hugo_Symbol
su2c_mrna <- su2c_mrna[, -1]

# cBioPortal exports are character columns: coerce to a numeric matrix
marna_cancer <- matrix(data = NA, ncol = ncol(su2c_mrna), nrow = nrow(su2c_mrna))
for (i in 1:ncol(su2c_mrna)) {
  marna_cancer[, i] <- as.numeric(su2c_mrna[, i])
}
colnames(marna_cancer) <- colnames(su2c_mrna)
rownames(marna_cancer) <- rownames(su2c_mrna)
su2c_mrna <- marna_cancer

# keep samples present in both tables, in the same order
su2c_cdata <- su2c_cdata[which(su2c_cdata$Sample_ID %in% colnames(su2c_mrna)), ]
rownames(su2c_cdata) <- su2c_cdata$Sample_ID
su2c_mrna <- su2c_mrna[, rownames(su2c_cdata)]

## Signature scoring -----------------------------------------------------------
trim24.ssgsea <- GSVA::gsva(su2c_mrna, t24, mx.diff = TRUE,
                            method = "ssgsea", parallel.sz = 4)

## Survival table --------------------------------------------------------------
# columns of the cBioPortal export (names as read by read.table, i.e. after
# make.names has replaced parentheses and hyphens with dots)
cols <- c(ABIENZA               = "Abiraterone_.ABI._and_Enzalutamide_.ENZA._Exposure_Status",
          OS                    = "Overall_Survival_.Months.",
          EVENT                 = "Overall_Survival_Status",
          prostatectomy_GLEASON = "Radical_Prostatectomy_Gleason_Score_for_Prostate_Cancer",
          PSA                   = "Prostate.specific_antigen",
          AR_score              = "AR_Score",
          NEPC_score            = "NEPC_Score")
stopifnot(all(cols %in% colnames(su2c_cdata)))

final_os <- su2c_cdata[, cols]
colnames(final_os) <- names(cols)

final_os$T24_signature <- trim24.ssgsea[1, ]

# stratification: upper quartile of the signature vs. all remaining patients
final_os$TRIMFINAL <- "lower"
final_os[final_os$T24_signature >= quantile(final_os$T24_signature)[4], ]$TRIMFINAL <- "upper"

## Overall survival by signature — Supplementary Fig. 1G -----------------------
fit <- survfit(Surv(OS, EVENT) ~ TRIMFINAL, data = final_os)
ggsurvplot(
  fit,
  data = final_os,
  risk.table = TRUE,
  pval = TRUE,
  pval.method = TRUE,
  conf.int = FALSE,
  xlim = c(0, 50),
  xlab = "Time in months",
  break.time.by = 20,
  ggtheme = theme_light(),
  risk.table.y.text.col = TRUE,
  risk.table.y.text = FALSE
)

log_rank_test <- survdiff(Surv(OS, EVENT) ~ TRIMFINAL, data = final_os)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
print(paste("Exact p-value:", p_value))   # 0.0216301964072785

## Covariates ------------------------------------------------------------------
# Gleason score grouped as 6-7 vs 8-10
# (the column is character: it also contains "UNK", which stays NA)
final_os$GGLEASON <- NA
final_os[final_os$prostatectomy_GLEASON %in% c("6", "7"), ]$GGLEASON <- "6_7"
final_os[final_os$prostatectomy_GLEASON %in% c("8", "9", "10"), ]$GGLEASON <- "8_9_10"

# ARPI exposure, with treatment-naive patients as reference level
final_os[final_os$ABIENZA == "On_treatment", ]$ABIENZA <- "Exposed"
final_os$ABIENZA <- relevel(as.factor(final_os$ABIENZA), ref = "Naive")

# AR amplification and TP53 / RB1 / PTEN status
su2c_amp <- read.table(alt_file, header = TRUE, row.names = 1)
su2c_amp <- su2c_amp[which(rownames(su2c_amp) %in% rownames(final_os)), ]
su2c_amp <- su2c_amp[rownames(final_os), ]
final_os <- cbind(final_os, su2c_amp[, c(3, 4, 5, 6)])

final_os$AR_AMP <- relevel(as.factor(final_os$AR_AMP), ref = "WT")

# mutations and homozygous deletions are pooled as altered
final_os$P53_lev <- "WT"
final_os[final_os$TP53 %in% c("MUT", "HOMODEL"), ]$P53_lev <- "MUTDEL"
final_os$RB1_lev <- "WT"
final_os[final_os$RB1 %in% c("MUT", "HOMODEL"), ]$RB1_lev <- "MUTDEL"
final_os$PTEN_lev <- "WT"
final_os[final_os$PTEN %in% c("MUT", "HOMODEL"), ]$PTEN_lev <- "MUTDEL"

final_os$P53_lev  <- relevel(as.factor(final_os$P53_lev),  ref = "WT")
final_os$RB1_lev  <- relevel(as.factor(final_os$RB1_lev),  ref = "WT")
final_os$PTEN_lev <- relevel(as.factor(final_os$PTEN_lev), ref = "WT")

## Multivariable Cox models — Supplementary Fig. 1H ---------------------------
cox_full <- coxph(Surv(OS, EVENT) ~ TRIMFINAL + ABIENZA + GGLEASON +
                    AR_AMP + P53_lev + RB1_lev, data = final_os)
cox_full
ggforest(cox_full, data = final_os)

# reduced models explored during the revision
cox_genomic <- coxph(Surv(OS, EVENT) ~ TRIMFINAL + AR_AMP + P53_lev + RB1_lev,
                     data = final_os)
ggforest(cox_genomic, data = final_os)

cox_gleason <- coxph(Surv(OS, EVENT) ~ TRIMFINAL + GGLEASON + P53_lev + RB1_lev,
                     data = final_os)
ggforest(cox_gleason, data = final_os)

## ARPI-naive patients — Supplementary Fig. 8C --------------------------------
final_os_naive <- final_os[which(final_os$ABIENZA == "Naive"), ]

fit <- survfit(Surv(OS, EVENT) ~ TRIMFINAL, data = final_os_naive)
ggsurvplot(
  fit,
  data = final_os_naive,
  risk.table = TRUE,
  pval = TRUE,
  conf.int = FALSE,
  xlim = c(0, 50),
  xlab = "Time in months",
  break.time.by = 20,
  ggtheme = theme_light(),
  risk.table.y.text.col = TRUE,
  risk.table.y.text = FALSE
)

log_rank_test <- survdiff(Surv(OS, EVENT) ~ TRIMFINAL, data = final_os_naive)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
print(paste("Exact p-value:", p_value))   # 0.103540789698585

cox_naive <- coxph(Surv(OS, EVENT) ~ TRIMFINAL + AR_AMP + P53_lev + RB1_lev,
                   data = final_os_naive)
cox_naive
ggforest(cox_naive, data = final_os_naive)

## ARPI-exposed patients — Supplementary Fig. 8D ------------------------------
final_os_exposed <- final_os[which(final_os$ABIENZA == "Exposed"), ]

fit <- survfit(Surv(OS, EVENT) ~ TRIMFINAL, data = final_os_exposed)
ggsurvplot(
  fit,
  data = final_os_exposed,
  risk.table = TRUE,
  pval = TRUE,
  conf.int = FALSE,
  xlim = c(0, 50),
  xlab = "Time in months",
  break.time.by = 20,
  ggtheme = theme_light(),
  risk.table.y.text.col = TRUE,
  risk.table.y.text = FALSE
)

log_rank_test <- survdiff(Surv(OS, EVENT) ~ TRIMFINAL, data = final_os_exposed)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
print(paste("Exact p-value:", p_value))   # 0.0176688791415422
