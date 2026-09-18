# Supplementary Fig. 24A
# ssGSEA scores in LuCaP147-HS and LuCaP147-CR xenografts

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
                   REP = rep(c(1,2,3), 2),
                   TREAT = c(rep("L147", 3), rep("L147CR", 3)))
rownames(annot) = annot$ID
annot$TREAT = factor(annot$TREAT, levels = c("L147", "L147CR"))

symbols = mapIds(org.Hs.eg.db, keys = rownames(rawcounts), column = "SYMBOL",
                 keytype = "ENSEMBL", multiVals = "first")

# vst ----
dds.design = model.matrix(~0 + TREAT, data = annot)
dds = DESeqDataSetFromMatrix(countData = rawcounts, colData = annot, design = dds.design)
dds = dds[rowSums(counts(dds)) > 0, ]
dds = DESeq(dds, betaPrior = FALSE)
vsd = vst(dds, blind = TRUE)

assay.pdx147 = assay(vsd)
rownames(assay.pdx147) = symbols[rownames(assay.pdx147)]
assay.pdx147 = assay.pdx147[which(!is.na(rownames(assay.pdx147))),]
assay.pdx147 = assay.pdx147[which(!duplicated(rownames(assay.pdx147))),]

# ssgsea ----
H = qusage::read.gmt("h.all.v7.1.symbols.gmt")
H$AR_GSET = c("KLK3","KLK2","TMPRSS2","FKBP5","NKX3-1","PLPP1","PMEPA1","PART1","ALDH1A3","STEAP4")

pdx147.gsva = gsva(assay.pdx147, H, mx.diff = TRUE, method = "ssgsea", parallel.sz = 4)

# boxplots ----
my_comparisons = list(c("L147", "L147CR"))

for (pathway in c("AR_GSET", "HALLMARK_ANDROGEN_RESPONSE", "HALLMARK_MYOGENESIS")) {

  df = data.frame(ID = colnames(pdx147.gsva),
                  GROUP = annot[colnames(pdx147.gsva),]$TREAT,
                  gene = as.numeric(pdx147.gsva[pathway,]))
  df = df[order(df$GROUP),]
  df$gene = df$gene / df$gene[which(df$GROUP == "L147")][1]

  g.plot = ggplot(df, aes(x = GROUP, y = gene, fill = GROUP)) +
    guides(fill = FALSE) +
    geom_boxplot(width = 0.30) +
    geom_jitter(aes(fill = GROUP), color = "black", shape = 21, size = 0.5,
                position = position_jitter(width = .04)) +
    theme_bw() + ggtitle(pathway) +
    stat_compare_means(comparisons = my_comparisons, method = "t.test")
  g.plot
  ggsave(paste0(pathway, ".svg"), g.plot, width = 3, height = 4)
}
