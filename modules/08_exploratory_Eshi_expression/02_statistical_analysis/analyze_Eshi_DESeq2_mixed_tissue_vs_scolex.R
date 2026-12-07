#!/usr/bin/env Rscript
# Differential-expression analysis of mixed metacestode tissue and protoscolex samples in E. shiquicus.
# Usage:
#   Rscript analyze_Eshi_DESeq2_mixed_tissue_vs_scolex.R gene_counts.txt OUTDIR

suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript analyze_Eshi_DESeq2_mixed_tissue_vs_scolex.R <gene_counts.txt> <outdir>")
}
count_file <- normalizePath(args[[1]], mustWork = TRUE)
outdir <- args[[2]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Samples 97 and 101 are metacestode tissue containing germinal layer;
# samples 99 and 103 are protoscoleces. These are two independent libraries
# per group, as recorded in the study analysis notes.
sample_info <- data.frame(
  sample = c("97", "99", "101", "103"),
  condition = factor(
    c("mixed_tissue", "protoscolex", "mixed_tissue", "protoscolex"),
    levels = c("protoscolex", "mixed_tissue")
  ),
  stringsAsFactors = FALSE
)
write.table(sample_info, file.path(outdir, "sample_metadata.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# featureCounts writes a one-line command comment before its tabular header.
fc <- read.delim(count_file, comment.char = "#", check.names = FALSE,
                 stringsAsFactors = FALSE)
required <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")
if (!all(required %in% colnames(fc))) stop("Unexpected featureCounts columns")
count_cols <- setdiff(colnames(fc), required)
sample_ids <- sub("^.*/([0-9]+)/Aligned\\.sortedByCoord\\.out\\.bam$", "\\1", count_cols)
if (!setequal(sample_ids, sample_info$sample)) {
  stop("Could not map featureCounts columns to sample IDs 97, 99, 101 and 103: ",
       paste(sample_ids, collapse = ","))
}
# Set columns explicitly in sample sheet order, independent of BAM path order.
counts <- as.matrix(fc[, count_cols, drop = FALSE])
colnames(counts) <- sample_ids
counts <- counts[, sample_info$sample, drop = FALSE]
rownames(counts) <- fc$Geneid
storage.mode(counts) <- "integer"
if (anyNA(counts) || any(counts < 0)) stop("Invalid raw counts")

rownames(sample_info) <- sample_info$sample
sample_info$sample <- NULL
dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = sample_info,
                              design = ~ condition)
dds <- dds[rowSums(counts(dds)) > 0, ]
dds <- DESeq(dds)

# Positive log2 fold changes mean higher expression in mixed metacestode tissue.
res <- results(dds, contrast = c("condition", "mixed_tissue", "protoscolex"),
               alpha = 0.05)
res_df <- as.data.frame(res)
res_df$GeneID <- rownames(res_df)
res_df <- res_df[, c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "GeneID")]
res_df <- res_df[order(res_df$pvalue, na.last = TRUE), ]
write.table(res_df, file.path(outdir, "DESeq2_mixed_tissue_vs_scolex.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

norm <- counts(dds, normalized = TRUE)
norm_df <- data.frame(GeneID = rownames(norm), norm, check.names = FALSE)
write.table(norm_df, file.path(outdir, "DESeq2_normalized_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
writeLines(capture.output(mcols(res)$description), file.path(outdir, "DESeq2_result_metadata.txt"))
message("Differential-expression analysis complete.")


