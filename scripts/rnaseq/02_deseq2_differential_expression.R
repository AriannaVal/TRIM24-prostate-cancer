# Differential expression + VST normalization
# Mirrors: "Gene Expression Quantification of Bulk RNA-Seq Data"
# DESeq2 v1.34.0, VST normalization, independent filtering enabled (default)

suppressMessages({
  library(DESeq2)
  library(tximport)
})

counts_dir   <- "results/rnaseq/star"
sample_sheet <- "data/rnaseq/sample_sheet.csv"   # columns: sample, condition, ...
out_dir      <- "results/rnaseq/deseq2"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

coldata <- read.csv(sample_sheet, row.names = "sample")

count_files <- file.path(counts_dir, rownames(coldata), "ReadsPerGene.out.tab")
stopifnot(all(file.exists(count_files)))

# STAR ReadsPerGene.out.tab column 2 = unstranded counts
# (strand-specific info intentionally not used, per Methods)
read_star_counts <- function(f) {
  tab <- read.table(f, skip = 4)
  setNames(tab[[2]], tab[[1]])
}
count_list <- lapply(count_files, read_star_counts)
cts <- do.call(cbind, count_list)
colnames(cts) <- rownames(coldata)

dds <- DESeqDataSetFromMatrix(
  countData = cts,
  colData   = coldata,
  design    = ~condition
)

dds <- DESeq(dds)  # independent filtering applied by default
vst_mat <- assay(vst(dds, blind = FALSE))

res <- results(dds)
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

write.csv(res_df, file.path(out_dir, "differential_expression.csv"), row.names = FALSE)
write.csv(vst_mat, file.path(out_dir, "vst_normalized_expression.csv"))

message("DESeq2 complete. Outputs written to ", out_dir)
