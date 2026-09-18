# Supplementary Fig. 23E
# ssGSEA scores in LNCaP TP53-/- RB1-/- xenografts: HS, CR and CR+ENZA

library(DESeq2)
library(org.Hs.eg.db)
library(GSVA)
library(qusage)
library(ggplot2)
library(ggpubr)

# import raw counts ----
targets = dir(pattern = "ReadsPerGene.out.tab")
temp = read.table(targets[1], header = F, row.names = 1, stringsAsFactors = F)

rawcounts = matrix(NA, ncol = length(targets), nrow = nrow(temp))
colnames(rawcounts) = targets
rownames(rawcounts) = rownames(temp)
for (i in 1:length(targets)) {
  rawcounts[,i] = read.table(targets[i], header = F, row.names = 1, stringsAsFactors = F)[,3]
}

rawcounts = rawcounts[grep("ENSG", rownames(rawcounts)),]
rownames(rawcounts) = sub("\\..*$", "", rownames(rawcounts))
colnames(rawcounts) = gsub(".ReadsPerGene.out.tab", "", colnames(rawcounts))

# annotations ----
annot = data.frame(ID = colnames(rawcounts),
                   REP = rep(c(1,2,3), each = 3),
                   TREAT = rep(c("CX", "ENZA", "PRECX"), 3))
rownames(annot) = annot$ID
annot$TREAT = factor(annot$TREAT, levels = c("PRECX", "CX", "ENZA"))

symbols = mapIds(org.Hs.eg.db, keys = rownames(rawcounts), column = "SYMBOL",
                 keytype = "ENSEMBL", multiVals = "first")

# vst ----
dds.design = model.matrix(~0 + TREAT, data = annot)
dds = DESeqDataSetFromMatrix(countData = rawcounts, colData = annot, design = dds.design)
dds = dds[rowSums(counts(dds)) > 0, ]
dds = DESeq(dds, betaPrior = FALSE)
vsd = vst(dds, blind = TRUE)

assay.dko = assay(vsd)
rownames(assay.dko) = symbols[rownames(assay.dko)]
assay.dko = assay.dko[which(!is.na(rownames(assay.dko))),]
assay.dko = assay.dko[which(!duplicated(rownames(assay.dko))),]

# ssgsea ----
H = qusage::read.gmt("h.all.v7.1.symbols.gmt")
H$AR_GSET = c("KLK3","KLK2","TMPRSS2","FKBP5","NKX3-1","PLPP1","PMEPA1","PART1","ALDH1A3","STEAP4")
H$NE_GSET = c("SYP","CHGA","CHGB","ENO2","CHRNB2","SCG3","SCN3A","PCSK1","ELAVL4","NKX2-1")

dko.gsva = gsva(assay.dko, H, mx.diff = TRUE, method = "ssgsea", parallel.sz = 4)

# boxplots ----
my_comparisons = list(c("PRECX","CX"), c("PRECX","ENZA"), c("CX","ENZA"))

for (pathway in c("AR_GSET", "HALLMARK_ANDROGEN_RESPONSE", "NE_GSET")) {

  df = data.frame(ID = colnames(dko.gsva),
                  GROUP = annot[colnames(dko.gsva),]$TREAT,
                  gene = as.numeric(dko.gsva[pathway,]))
  df = df[order(df$GROUP),]
  df$gene = df$gene / df$gene[which(df$GROUP == "PRECX")][1]

  g.plot = ggplot(df, aes(x = GROUP, y = gene, fill = GROUP)) +
    guides(fill = FALSE) +
    geom_boxplot(width = 0.30) +
    geom_jitter(aes(fill = GROUP), color = "black", shape = 21, size = 0.5,
                position = position_jitter(width = .04)) +
    theme_bw() + ggtitle(pathway) +
    stat_compare_means(comparisons = my_comparisons, method = "t.test")
  g.plot
  ggsave(paste0(pathway, ".svg"), g.plot, width = 5, height = 6)
}
