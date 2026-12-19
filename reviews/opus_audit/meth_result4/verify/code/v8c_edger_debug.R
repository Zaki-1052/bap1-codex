# research/reviews/opus_audit/meth_result4/verify/code/v8c_edger_debug.R
# Diagnose why the verifier's edgeR QL (v8b) gave 0 island/TSS calls while the
# auditor reports 164/95: compare lib.size conventions and the legacy/new QL fit.
suppressMessages({library(edgeR)})
SCR <- "/data2/codex/work/scratch/opus_audit/meth_result4_verify"
meta <- read.delim("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/metadata.tsv")
G <- ifelse(meta$condition == "mutant", 1, -1); S <- ifelse(meta$sex == "male", 1, -1); B <- ifelse(meta$batch == 2, 1, -1)
for (ctx in c("islands", "tss")) {
  d <- read.delim(file.path(SCR, paste0(ctx, "_counts.tsv.gz")), colClasses = c(chrom = "character"))
  d <- d[d$tested == "True" | d$tested == TRUE, ]
  tot <- as.matrix(d[, paste0("tot_", 0:7)]); k <- as.matrix(d[, paste0("mc_", 0:7)])
  ke <- rowSums(k) > 0 & rowSums(tot - k) > 0
  cnt <- cbind(k, tot - k)[ke, ]
  samp <- factor(rep(1:8, 2)); isMe <- rep(c(1, 0), each = 8)
  X <- cbind(model.matrix(~ 0 + samp), G = isMe * rep(G, 2), S = isMe * rep(S, 2), B = isMe * rep(B, 2))
  for (ls in c("colsum", "1e6")) for (leg in c(FALSE)) {
    lib <- if (ls == "colsum") rep(colSums(tot), 2) else rep(1e6, 16)
    fit <- glmQLFit(cnt, X, lib.size = lib, robust = TRUE, legacy = leg)
    t <- glmQLFTest(fit, coef = "G")
    p <- rep(1, nrow(d)); p[ke] <- t$table$PValue
    cat(ctx, "lib", ls, "legacy", leg, "calls", sum(p.adjust(p, "BH") < 0.05), "min p", signif(min(t$table$PValue), 3),
        "df.prior median", signif(median(fit$df.prior), 3), "\n")
  }
}
