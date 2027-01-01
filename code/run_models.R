suppressMessages({library(DESeq2); library(apeglm)})
D <- commandArgs(TRUE)[1]; O <- file.path(D, "R_models"); mods <- read.csv(file.path(O, "models.csv"), stringsAsFactors = FALSE)
for (i in seq_len(nrow(mods))) {
  tag <- mods$tag[i]; des <- mods$design[i]
  cm <- as.matrix(read.csv(file.path(O, paste0(tag, "_counts.csv")), row.names = 1, check.names = FALSE)); md <- read.csv(file.path(O, paste0(tag, "_meta.csv")), row.names = 1, check.names = FALSE, stringsAsFactors = FALSE); md <- md[colnames(cm), , drop = FALSE]
  md$group <- factor(md$group, levels = c("low", "high")); if ("sub4" %in% colnames(md)) md$sub4 <- factor(md$sub4, levels = c("NSMP", "hyper", "amb", "CNH")[c("NSMP", "hyper", "amb", "CNH") %in% unique(md$sub4)]); if ("site" %in% colnames(md)) md$site <- factor(md$site)
  dds <- suppressMessages(DESeqDataSetFromMatrix(countData = round(cm), colData = md, design = as.formula(des))); dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  res <- results(dds, contrast = c("group", "high", "low")); shr <- suppressMessages(lfcShrink(dds, coef = "group_high_vs_low", type = "apeglm", quiet = TRUE))
  out <- data.frame(baseMean = res$baseMean, log2FoldChange = res$log2FoldChange, lfcSE = res$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj, lfc_shrunk = shr$log2FoldChange, row.names = rownames(res)); write.csv(out, file.path(O, paste0("R_", tag, ".csv")))
  cat(sprintf("%s: n=%d genes=%d padj<0.05=%d DEG(0.58)=%d\n", tag, ncol(cm), nrow(cm), sum(out$padj < 0.05, na.rm = TRUE), sum(out$padj < 0.05 & abs(out$lfc_shrunk) > 0.58, na.rm = TRUE)))
}
