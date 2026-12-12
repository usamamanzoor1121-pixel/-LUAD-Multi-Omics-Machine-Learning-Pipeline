#  Differential expression with the reference R implementation of DESeq2.
#  ===========================================================================
#  The study's primary differential-expression result is produced in Python with
#  pydeseq2, a reimplementation whose authors state it yields results that are
#  similar but not identical to R DESeq2. Because R DESeq2 is the reference
#  implementation and the method the literature cites, it is run here on exactly
#  the same count matrix, design and gene filter, so the two analyses differ in
#  nothing but their code.
#
#  Defaults are used on both sides -- no betaPrior, Wald test, independent
#  filtering on -- so the comparison reflects the behaviour a reader reproducing
#  either pipeline would actually get.
#
#  scripts/transcriptomics/06_compare_implementations.py then quantifies the
#  agreement: fold-change correlation, overlap of the significant sets, rank
#  concordance, and whether the fold-change-ranked selection that feeds the
#  interaction-network step is affected.
#
#  Requires R with Bioconductor DESeq2 (see environment/software_versions.txt).
#  Run after scripts/preprocessing/03_build_expression_matrix.py.
#
#  Inputs   data/processed/LUAD_raw_counts.csv
#           data/processed/gene_count_filter.csv
#           data/processed/rnaseq_sample_metadata.csv
#           data/processed/gene_annotation.csv
#  Outputs  results/tables/LUAD_DEG_results_R_DESeq2.csv

suppressPackageStartupMessages({
  library(DESeq2)
})

t0 <- Sys.time()
# this script lives at scripts/transcriptomics/, so the repository root is two up
root <- normalizePath(".")
args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(script_path) == 1) {
  root <- normalizePath(file.path(dirname(script_path), "..", ".."))
}
cat("project root:", root, "\n")

procf <- file.path(root, "data", "processed")
outdir <- file.path(root, "results", "tables")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat("==============================================================\n")
cat("Differential expression with the reference R DESeq2\n")
cat("sessionInfo (key packages):\n")
cat("  R:", R.version.string, "\n")
cat("  DESeq2:", as.character(packageVersion("DESeq2")), "\n")
cat("==============================================================\n")

cat("reading count matrix ...\n")
counts <- read.csv(file.path(procf, "LUAD_raw_counts.csv"),
                   row.names = 1, check.names = FALSE)
keep <- read.csv(file.path(procf, "gene_count_filter.csv"), row.names = 1)
counts <- counts[rownames(counts) %in% rownames(keep)[keep$passed_count_filter == "True" |
                                                      keep$passed_count_filter == TRUE], ,
                 drop = FALSE]
cat("  matrix:", nrow(counts), "genes x", ncol(counts), "samples\n")

meta <- read.csv(file.path(procf, "rnaseq_sample_metadata.csv"),
                 check.names = FALSE)
rownames(meta) <- meta$sample_submitter_id
meta <- meta[colnames(counts), , drop = FALSE]
meta$condition <- factor(ifelse(meta$sample_type == "Primary Tumor", "Tumor", "Normal"),
                         levels = c("Normal", "Tumor"))
cat("  design:", paste(names(table(meta$condition)), table(meta$condition),
                       sep = "=", collapse = ", "), "\n")

stopifnot(all(colnames(counts) == rownames(meta)))

counts_int <- round(as.matrix(counts))
mode(counts_int) <- "integer"

dds <- DESeqDataSetFromMatrix(countData = counts_int,
                              colData = meta,
                              design = ~ condition)
cat("running DESeq() ...\n")
dds <- DESeq(dds, quiet = FALSE)

res <- results(dds, contrast = c("condition", "Tumor", "Normal"))
cat("\nDESeq2 results summary:\n")
print(summary(res))

out <- as.data.frame(res)
out$gene_id <- rownames(out)
out <- out[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
names(out)[names(out) == "log2FoldChange"] <- "log2FC"

annot <- read.csv(file.path(procf, "gene_annotation.csv"))
out <- merge(out, annot, by = "gene_id", all.x = TRUE)
out$regulation <- ifelse(!is.na(out$padj) & out$padj < 0.05 & out$log2FC > 1.5, "UP",
                  ifelse(!is.na(out$padj) & out$padj < 0.05 & out$log2FC < -1.5, "DOWN", "NS"))

sig <- out[out$regulation != "NS", ]
pc <- sig[sig$gene_type == "protein_coding", ]
cat("\n--- R DESeq2 results ---\n")
cat("genes tested               :", sum(!is.na(out$padj)), "\n")
cat("significant (all biotypes) :", nrow(sig),
    sprintf("(%d up / %d down)\n", sum(sig$regulation == "UP"), sum(sig$regulation == "DOWN")))
cat("significant protein-coding :", nrow(pc),
    sprintf("(%d up / %d down)\n", sum(pc$regulation == "UP"), sum(pc$regulation == "DOWN")))

write.csv(out, file.path(outdir, "LUAD_DEG_results_R_DESeq2.csv"), row.names = FALSE)
cat("\nwritten:", file.path(outdir, "LUAD_DEG_results_R_DESeq2.csv"), "\n")
cat("elapsed:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
