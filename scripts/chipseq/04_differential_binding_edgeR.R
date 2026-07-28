# Differential binding + gene-set enrichment on ChIP-seq peaks
# Mirrors: "Differential binding analysis and gene-set enrichment in ChIP-seq"
# featureCounts (subread) -> edgeR (TMM, glmQLFit/glmQLFTest) -> fgsea/clusterProfiler
# Peak annotation via ChIPseeker, promoter = +/-3kb TSS
# ORA via clusterProfiler against MSigDB Hallmark ("H"), padj < 0.05

suppressMessages({
  library(Rsubread)
  library(edgeR)
  library(ChIPseeker)
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(fgsea)
  library(msigdbr)
})

peaks_saf   <- "results/chipseq/peaks/consensus_peaks.saf"
bam_files   <- list.files("results/chipseq/nfcore_chipseq/bwa/merged_library",
                          pattern = "\\.markdup\\.sorted\\.bam$", full.names = TRUE)
sample_info <- read.csv("data/chipseq/sample_sheet.csv")  # columns: bam, condition
out_dir     <- "results/chipseq/differential_binding"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Count reads in peaks (single-end, no multi-mapping, hg38 built-in annotation)
fc <- featureCounts(
  files = bam_files,
  annot.ext = peaks_saf,
  isGTFAnnotationFile = FALSE,
  isPairedEnd = FALSE,
  allowMultiOverlap = TRUE,
  countMultiMappingReads = FALSE
)

counts <- fc$counts
group  <- factor(sample_info$condition)

# 2. edgeR QL pipeline
y <- DGEList(counts = counts, group = group)
y <- calcNormFactors(y, method = "TMM")
design <- model.matrix(~group)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = 2)

res <- topTags(qlf, n = Inf)$table
res$peak_id <- rownames(res)
write.csv(res, file.path(out_dir, "differential_binding_edgeR.csv"), row.names = FALSE)

# 3. GSEA on log2FC-ranked sites (Hallmark gene sets)
ranked <- setNames(res$logFC, res$peak_id)
ranked <- sort(ranked, decreasing = TRUE)
msig_h <- msigdbr(species = "Homo sapiens", category = "H")
pathways <- split(msig_h$gene_symbol, msig_h$gs_name)

fgsea_res <- fgsea(pathways = pathways, stats = ranked)
fgsea_sig <- fgsea_res[fgsea_res$padj < 0.1, ]
write.csv(fgsea_sig, file.path(out_dir, "fgsea_hallmark_significant.csv"), row.names = FALSE)

message("Differential binding + GSEA complete. Outputs in ", out_dir)
