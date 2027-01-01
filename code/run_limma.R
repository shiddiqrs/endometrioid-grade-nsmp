suppressMessages(library(limma))
D <- commandArgs(TRUE)[1]
run <- function(expr_file, meta_file, formula_txt, out_prefix) {
  E <- as.matrix(read.csv(expr_file, row.names = 1, check.names = FALSE)); M <- read.csv(meta_file, row.names = 1, check.names = FALSE)
  common <- intersect(colnames(E), rownames(M)); E <- E[, common]; M <- M[common, , drop = FALSE]
  M$prep <- if ("prep" %in% colnames(M)) factor(M$prep) else NULL
  des <- model.matrix(as.formula(formula_txt), data = M); E <- E[, rownames(des)]
  cat(sprintf("%s: n=%d, design columns: %s\n", out_prefix, ncol(E), paste(colnames(des), collapse = ", ")))
  for (mode in c("default", "trend_robust")) {
    fit <- lmFit(E, des); fit <- if (mode == "default") eBayes(fit) else eBayes(fit, trend = TRUE, robust = TRUE)
    tt <- topTable(fit, coef = "g3", number = Inf, sort.by = "none"); write.csv(tt, file.path(D, paste0("limmaR_", out_prefix, "_", mode, ".csv")))
    cat(sprintf("  [%s] genes=%d, FDR<0.05: %d, prior df: %s\n", mode, nrow(tt), sum(tt$adj.P.Val < 0.05), paste(round(unique(fit$df.prior)[1], 1), collapse = "")))
  }
}
run(file.path(D, "validation_expr.csv"), file.path(D, "validation_meta_for_R.csv"), "~ g3 + prep", "GSE17025_prep")
run(file.path(D, "geo2", "expo_log2_genes.csv"), file.path(D, "geo2", "expo_meta.csv"), "~ g3 + age_num", "expO_age")
run(file.path(D, "geo2", "expo_log2_genes.csv"), file.path(D, "geo2", "expo_meta.csv"), "~ g3 + age_num + adv", "expO_age_stage")
