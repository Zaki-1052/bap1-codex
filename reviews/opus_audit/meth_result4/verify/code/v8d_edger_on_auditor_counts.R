# research/reviews/opus_audit/meth_result4/verify/code/v8d_edger_on_auditor_counts.R
# Cross-application: verifier's edgeR construction on the AUDITOR's island counts,
# and the auditor's construction (modelMatrixMeth, 0/1 design) on the VERIFIER's
# counts, to locate the source of the 164-vs-0 island edgeR call discrepancy.
suppressMessages({library(edgeR)})
meta <- read.delim("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/metadata.tsv")
ids <- c('evoC-Bap1-ctrl-F','evoC-Bap1-ctrl-F-B2','evoC-Bap1-ctrl-M','evoC-Bap1-ctrl-M-B2',
         'evoC-Bap1-mut-F','evoC-Bap1-mut-F-B2','evoC-Bap1-mut-M','evoC-Bap1-mut-M-B2')
md <- meta[match(ids, meta$sample_id), ]
aud <- read.delim("/data2/codex/research/reviews/opus_audit/meth_result4/results/counts_cgi.tsv.gz", check.names = FALSE, colClasses = c(Chromosome = "character"))
aud <- aud[aud$Chromosome %in% as.character(1:19), ]
A <- as.matrix(aud[, paste0(ids, "|mc")]); N <- as.matrix(aud[, paste0(ids, "|n")])
keep <- rowSums(N == 0) == 0; A <- A[keep, ]; N <- N[keep, ]
cat("auditor island rows (auto, all pools covered):", nrow(A), "\n")
mine <- read.delim("/data2/codex/work/scratch/opus_audit/meth_result4_verify/islands_counts.tsv.gz", colClasses = c(chrom = "character"))
mine <- mine[mine$tested == "True" | mine$tested == TRUE, ]
o <- match(ids, meta$sample_id) - 1   # my columns are in metadata order
MA <- as.matrix(mine[, paste0("mc_", o)]); MN <- as.matrix(mine[, paste0("tot_", o)])
run_aud <- function(a, n) {   # auditor construction
  md$gt <- as.integer(md$condition == "mutant"); md$male <- as.integer(md$sex == "male")
  xg <- model.matrix(~ male + factor(batch) + gt, md); model <- modelMatrixMeth(xg)
  kp <- rowSums(a) > 0 & rowSums(n - a) > 0
  k <- matrix(NA_real_, sum(kp), 16); k[, seq(1, 16, 2)] <- a[kp, ]; k[, seq(2, 16, 2)] <- (n - a)[kp, ]
  fit <- glmQLFit(k, design = model, lib.size = rep(1e6, 16), robust = TRUE, legacy = FALSE)
  t <- glmQLFTest(fit, coef = ncol(model)); p <- rep(1, nrow(a)); p[kp] <- t$table$PValue
  c(calls = sum(p.adjust(p, "BH") < 0.05), minp = min(p), dfprior = median(fit$df.prior))
}
run_mine <- function(a, n) {   # verifier construction (v8b)
  G <- ifelse(md$condition == "mutant", 1, -1); S <- ifelse(md$sex == "male", 1, -1); B <- ifelse(md$batch == 2, 1, -1)
  kp <- rowSums(a) > 0 & rowSums(n - a) > 0
  cnt <- cbind(a, n - a)[kp, ]; samp <- factor(rep(1:8, 2)); isMe <- rep(c(1, 0), each = 8)
  X <- cbind(model.matrix(~ 0 + samp), G = isMe * rep(G, 2), S = isMe * rep(S, 2), B = isMe * rep(B, 2))
  fit <- glmQLFit(cnt, X, lib.size = rep(1e6, 16), robust = TRUE, legacy = FALSE)
  t <- glmQLFTest(fit, coef = "G"); p <- rep(1, nrow(a)); p[kp] <- t$table$PValue
  c(calls = sum(p.adjust(p, "BH") < 0.05), minp = min(p), dfprior = median(fit$df.prior))
}
cat("auditor code, auditor counts:", run_aud(A, N), "\n")
cat("verifier code, auditor counts:", run_mine(A, N), "\n")
cat("auditor code, verifier counts:", run_aud(MA, MN), "\n")
cat("verifier code, verifier counts:", run_mine(MA, MN), "\n")
