# Kaplan-Meier + multivariable Cox regression on TRIM24 signature (SU2C cohort)
# Mirrors: "Survival Analysis"
# R packages: survival, survminer; significance p < 0.05; PH assumptions checked

suppressMessages({
  library(survival)
  library(survminer)
})

scores   <- read.csv("results/clinical/trim24_ssgsea_scores.csv")
clinical <- read.csv("data/clinical/SU2C_clinical_outcomes.csv")
# expected columns: sample, os_time, os_event, gleason_score, ar_amplification,
#                   tp53_alteration, rb1_alteration, prior_arpi_exposure

df <- merge(scores, clinical, by = "sample")

# Stratify by quartile (upper vs. lower)
q <- quantile(df$TRIM24_ssGSEA, probs = c(0.25, 0.75))
df$signature_group <- NA
df$signature_group[df$TRIM24_ssGSEA >= q[2]] <- "High (upper quartile)"
df$signature_group[df$TRIM24_ssGSEA <= q[1]] <- "Low (lower quartile)"
df_km <- df[!is.na(df$signature_group), ]

# Kaplan-Meier
fit_km <- survfit(Surv(os_time, os_event) ~ signature_group, data = df_km)
p_km <- ggsurvplot(fit_km, data = df_km, pval = TRUE, risk.table = TRUE)
ggsave("results/clinical/km_trim24_signature.pdf", plot = p_km$plot, width = 7, height = 6)

# Multivariable Cox model, adjusting for Gleason, AR amp, TP53/RB1 status
cox_fit <- coxph(Surv(os_time, os_event) ~ TRIM24_ssGSEA + gleason_score +
                    ar_amplification + tp53_alteration + rb1_alteration,
                  data = df)
print(summary(cox_fit))

ph_test <- cox.zph(cox_fit)
print(ph_test)

write.csv(as.data.frame(summary(cox_fit)$coefficients),
          "results/clinical/cox_model_summary.csv")

# Subgroup analysis: naive vs. exposed to abiraterone/enzalutamide
for (grp in unique(df$prior_arpi_exposure)) {
  sub <- df[df$prior_arpi_exposure == grp, ]
  fit_sub <- survfit(Surv(os_time, os_event) ~ signature_group,
                      data = sub[!is.na(sub$signature_group), ])
  p_sub <- ggsurvplot(fit_sub, data = sub, pval = TRUE)
  ggsave(sprintf("results/clinical/km_trim24_signature_%s.pdf", grp),
         plot = p_sub$plot, width = 7, height = 6)
}
