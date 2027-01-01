suppressMessages({library(DESeq2); library(apeglm)})
D <- commandArgs(TRUE)[1]
run <- function(counts_file, meta_file, design_txt, tag) {
  cm <- as.matrix(read.csv(counts_file, row.names = 1, check.names = FALSE)); md <- read.csv(meta_file, row.names = 1, check.names = FALSE); md <- md[colnames(cm), , drop = FALSE]
  md$group <- factor(md$group, levels = c("low", "high")); if ("sub4" %in% colnames(md)) md$sub4 <- factor(md$sub4, levels = c("NSMP", "hyper", "amb"))
  dds <- DESeqDataSetFromMatrix(countData = round(cm), colData = md, design = as.formula(design_txt)); dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("group", "high", "low")); coefn <- "group_high_vs_low"; shr <- lfcShrink(dds, coef = coefn, type = "apeglm", quiet = TRUE)
  out <- data.frame(baseMean = res$baseMean, log2FoldChange = res$log2FoldChange, lfcSE = res$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj, lfc_shrunk = shr$log2FoldChange, row.names = rownames(res))
  write.csv(out, file.path(D, paste0("R_deseq2_", tag, ".csv"))); cat(sprintf("%s: n=%d, genes=%d, padj<0.05: %d, padj<0.05 & |shrunk LFC|>0.58: %d\n", tag, ncol(cm), nrow(cm), sum(out$padj < 0.05, na.rm = TRUE), sum(out$padj < 0.05 & abs(out$lfc_shrunk) > 0.58, na.rm = TRUE)))
}
run(file.path(D, "R_tcga_counts.csv"), file.path(D, "R_tcga_meta.csv"), "~ age_z + adv + group", "tcga_stage")
run(file.path(D, "R_cptac_counts.csv"), file.path(D, "R_cptac_meta.csv"), "~ age_z + adv + sub4 + group", "cptac_A")
