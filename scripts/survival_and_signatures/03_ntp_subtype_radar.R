# -----------------------------------------------------------------------------
# CRPC subtype assignment by Nearest Template Prediction (NTP) and radar plots
#
# Samples are classified against the four CRPC subtype templates (AR, WNT, NE,
# SCL) with CMScaller::ntp (10,000 permutations). NTP distances are turned into
# similarity scores (1 - distance) and displayed as radar plots; dimensions
# differing significantly between conditions are marked with an asterisk.
#
# Datasets:
#   - LuCaP-147 xenografts, hormone-sensitive (HS) vs castration-resistant (CR)
#   - LNCaP xenografts, pre-castration / castration / castration + ENZA
#   - LNCaP TP53/RB1 double-knockout (DKO) cells
#
# Inputs:
#   - STAR ReadsPerGene.out.tab files for the LuCaP-147 samples
#   - raw count matrices (genes x samples, Ensembl IDs) for the LNCaP and DKO
#     datasets, with a sample annotation table for the LNCaP one
#   - subtype templates (probe / class), Ensembl gene IDs
# -----------------------------------------------------------------------------

library(DESeq2)
library(CMScaller)   # remotes::install_github("peterawe/CMScaller")
library(fmsb)

## Paths -----------------------------------------------------------------------
counts_dir       <- "data/rnaseq/lucap147"       # *ReadsPerGene.out.tab files
template_file    <- "data/signatures/subtype_templates_4groups.txt"
lncap_counts     <- "data/rnaseq/lncap_counts.tsv"
lncap_annot_file <- "data/rnaseq/lncap_annotation.tsv"
dko_counts       <- "data/rnaseq/lncap_dko_counts.tsv"

# subtype axes, in the order used in the radar plots
sig_cols <- c("d.CRPC-AR", "d.CRPC-WNT", "d.CRPC-NE", "d.CRPC-SCL")

## Helpers ---------------------------------------------------------------------
# read the subtype templates and strip the Ensembl version suffix
read_templates <- function(path) {
  templates <- read.table(path, header = TRUE)
  keep <- grep(cbind(unlist(strsplit(templates$probe, ".", fixed = TRUE))),
               pattern = "ENSG")
  templates$probe <- cbind(unlist(strsplit(templates$probe, ".", fixed = TRUE)))[keep]
  templates
}

# NTP on a raw count matrix, TMM-adjusted
run_ntp <- function(counts, templates, nPerm = 10000) {
  emat <- ematAdjust(emat = counts, normMethod = "TMM")
  ntp(emat, templates, doPlot = TRUE, nPerm = nPerm)
}

# radar chart of similarity scores, one polygon per sample, coloured by group
radar_subtypes <- function(res, groups, colours, sig_dims = character(0)) {
  radar_values <- 1 - res[, sig_cols]

  radar_df <- rbind(apply(radar_values, 2, max),
                    apply(radar_values, 2, min),
                    radar_values)
  rownames(radar_df)[1:2] <- c("max", "min")

  fill_colours <- sapply(colours[groups],
                         function(col) adjustcolor(col, alpha.f = 0.3))

  radarchart(radar_df,
             axistype = 1,
             seg = 5,
             pcol = colours[groups],
             pfcol = fill_colours,
             plty = 1,
             cglcol = "grey",
             cglty = 1,
             cglwd = 0.8,
             vlcex = 0.8)
  legend("topright", legend = unique(groups), col = colours[unique(groups)],
         lty = 1, bty = "n")

  # asterisks on the axes that differ significantly between groups
  N <- length(sig_cols)
  angles <- pi / 2 - 2 * pi * (0:(N - 1)) / N
  label_radius <- max(apply(radar_values, 2, max)) * 1.1
  for (i in seq_along(sig_cols)) {
    if (sig_cols[i] %in% sig_dims) {
      text(cos(angles[i]) * label_radius, sin(angles[i]) * label_radius,
           "*", cex = 1.5, font = 2)
    }
  }
}

templates.1 <- read_templates(template_file)

## LuCaP-147: raw counts from STAR ---------------------------------------------
targets <- dir(counts_dir, pattern = "*ReadsPerGene.out.tab", full.names = TRUE)
temp <- read.table(targets[1], header = FALSE, row.names = 1, stringsAsFactors = FALSE)

pdx147.rawcounts <- matrix(data = NA, ncol = length(targets), nrow = nrow(temp))
colnames(pdx147.rawcounts) <- basename(targets)
rownames(pdx147.rawcounts) <- rownames(temp)
for (i in seq_along(targets)) {
  # column 3 = counts for the second read strand
  pdx147.rawcounts[, i] <- read.table(targets[i], header = FALSE, row.names = 1,
                                      stringsAsFactors = FALSE)[, 3]
}

# drop the STAR summary rows (N_unmapped etc.) and keep Ensembl gene IDs only
pdx147.rawcounts <- pdx147.rawcounts[grep("_", rownames(pdx147.rawcounts),
                                          invert = TRUE), ]
keep <- grep(cbind(unlist(strsplit(rownames(pdx147.rawcounts), ".", fixed = TRUE))),
             pattern = "ENSG")
rownames(pdx147.rawcounts) <-
  cbind(unlist(strsplit(rownames(pdx147.rawcounts), ".", fixed = TRUE)))[keep]
pdx147.rawcounts <- pdx147.rawcounts[grep("ENSG", rownames(pdx147.rawcounts)), ]

colnames(pdx147.rawcounts) <- gsub("-", "_", colnames(pdx147.rawcounts))
colnames(pdx147.rawcounts) <- gsub(".ReadsPerGene.out.tab", "",
                                   colnames(pdx147.rawcounts))

pdx147_annot <- data.frame(
  ID    = colnames(pdx147.rawcounts),
  REP   = rep(c(1, 2, 3), 2),
  TREAT = c("L147", "L147", "L147", "L147CR", "L147CR", "L147CR")
)
rownames(pdx147_annot) <- pdx147_annot$ID

## LuCaP-147: NTP and radar — HS vs CR ----------------------------------------
res_p147 <- run_ntp(pdx147.rawcounts, templates.1)

groups_p147  <- ifelse(grepl("^LUCAP", rownames(res_p147)), "HS", "CR")
colours_p147 <- c(HS = "#FC4E07", CR = "#00AFBB")

# Welch t-test per subtype axis, HS vs CR
radar_values <- 1 - res_p147[, sig_cols]
p_values <- sapply(sig_cols, function(dim_col) {
  t.test(radar_values[groups_p147 == "HS", dim_col],
         radar_values[groups_p147 == "CR", dim_col])$p.value
})
p_values

radar_subtypes(res_p147, groups_p147, colours_p147,
               sig_dims = names(p_values)[p_values < 0.05])

## LNCaP xenografts: NTP and radar --------------------------------------------
# gene x sample raw count matrix, plus a table with Cell_line and TREATMENT
lncap.rawcounts <- as.matrix(read.table(lncap_counts, header = TRUE,
                                        row.names = 1, check.names = FALSE))
lncap_annot <- read.table(lncap_annot_file, header = TRUE, row.names = 1)

lncap.rawcounts <- lncap.rawcounts[, rownames(lncap_annot)]
colnames(lncap.rawcounts) <- paste0(lncap_annot$Cell_line, lncap_annot$TREATMENT,
                                    rep(c(1, 2, 3, 4), 3))
res_lncap <- run_ntp(lncap.rawcounts, templates.1)

# conditions are encoded in the sample names: PRE_CX, CX, ENZA
groups_lncap  <- substring(rownames(res_lncap), 4)
colours_lncap <- setNames(c("#00AFBB", "#E7B800", "#FC4E07")[1:length(unique(groups_lncap))],
                          unique(groups_lncap))

# one-way ANOVA per subtype axis across the three conditions
p_values <- sapply(sig_cols, function(dim_col) {
  summary(aov(res_lncap[[dim_col]] ~ groups_lncap))[[1]][["Pr(>F)"]][1]
})
p_values

radar_subtypes(res_lncap, groups_lncap, colours_lncap,
               sig_dims = names(p_values)[p_values < 0.05])

## LNCaP TP53/RB1 double knockout: NTP and radar ------------------------------
dko.rawcounts <- as.matrix(read.table(dko_counts, header = TRUE,
                                      row.names = 1, check.names = FALSE))
res_dko <- run_ntp(dko.rawcounts, templates.1)

groups_dko  <- substring(rownames(res_dko), 4)
colours_dko <- setNames(c("#00AFBB", "#E7B800", "#FC4E07")[1:length(unique(groups_dko))],
                        unique(groups_dko))

p_values <- sapply(sig_cols, function(dim_col) {
  summary(aov(res_dko[[dim_col]] ~ groups_dko))[[1]][["Pr(>F)"]][1]
})
p_values

radar_subtypes(res_dko, groups_dko, colours_dko,
               sig_dims = names(p_values)[p_values < 0.05])
