# research/reviews/opus_audit/meth_result4/verify/code/v8e_island_tss_models_fixed.R
# v8e: v8b with the verifier's edgeR design bug fixed. v8/v8b omitted the
# Me-indicator (overall methylation level) column, forcing mean logit(Me/Un) = 0;
# the misfit inflated dispersion and gave 0 calls (see v8d cross-application).
# v8b: same as v8 but (after v8 gave 0 calls) rows that cannot inform a variance
# model are excluded from the FIT and kept in the BH denominator with p = 1:
#  limma: rows with zero residual variance (e.g. 0% in all pools);
#  edgeR: rows with no successes or no failures in any pool (all-zero Me column).
# v8 left them in, which collapses the empirical-Bayes prior (many zero variances).
# Pool-level genotype and sex tests for autosomal CpG islands and TSS regions on
# counts rebuilt independently from the Tabix export (v5). Features = those
# tested in the archived BEDs. Models:
#  - limma on asin(sqrt(frac)), trend on log10(CpGs used), robust eBayes;
#  - edgeR QL paired success/other counts (Chen et al. 2017 style): one sample
#    effect per pool on both columns, G + S + B effects on the success column.
# Sex calibration: limma designs [1,G,B,S,X] for the four interaction pseudo-factors.
suppressMessages({library(limma); library(edgeR)})
cat("start", format(Sys.time(), tz = "UTC"), "UTC\n")
SCR <- "/data2/codex/work/scratch/opus_audit/meth_result4_verify"
OUT <- "/data2/codex/research/reviews/opus_audit/meth_result4/verify/results"
meta <- read.delim("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/metadata.tsv")
G <- ifelse(meta$condition == "mutant", 1, -1); S <- ifelse(meta$sex == "male", 1, -1); B <- ifelse(meta$batch == 2, 1, -1)
geno <- list(); sexr <- list()
for (ctx in c("islands", "tss")) {
  d <- read.delim(file.path(SCR, paste0(ctx, "_counts.tsv.gz")), colClasses = c(chrom = "character"))
  d <- d[d$tested == "True" | d$tested == TRUE, ]
  stopifnot(all(d$pass_cpg > 0))
  tot <- as.matrix(d[, paste0("tot_", 0:7)])
  for (mark in c("mc", "hmc")) {
    k <- as.matrix(d[, paste0(mark, "_", 0:7)])
    fr <- k / tot
    Y <- asin(sqrt(fr))
    des <- cbind(1, G = G, S = S, B = B)
    good <- apply(Y, 1, var) > 1e-12
    f <- eBayes(lmFit(Y[good, ], des), trend = log10(d$pass_cpg[good]), robust = TRUE)
    p_l <- rep(1, nrow(Y)); p_l[good] <- f$p.value[, "G"]
    q_l <- p.adjust(p_l, "BH")
    # edgeR QL
    cnt <- cbind(k, tot - k); colnames(cnt) <- c(paste0("Me", 1:8), paste0("Un", 1:8))
    samp <- factor(rep(1:8, 2)); isMe <- rep(c(1, 0), each = 8)
    X <- model.matrix(~ 0 + samp)
    X <- cbind(X, Me = isMe, G = isMe * rep(G, 2), S = isMe * rep(S, 2), B = isMe * rep(B, 2))
    ke <- rowSums(k) > 0 & rowSums(tot - k) > 0
    y <- DGEList(cnt[ke, ], lib.size = rep(colSums(tot), 2))
    fit <- glmQLFit(y, X, robust = TRUE)
    qt <- glmQLFTest(fit, coef = "G")
    p_e <- rep(1, nrow(k)); p_e[ke] <- qt$table$PValue
    q_e <- p.adjust(p_e, "BH")
    geno[[paste(ctx, mark)]] <- data.frame(context = ctx, mark = mark, n = nrow(d),
      limma_asin_calls = sum(q_l < 0.05), limma_asin_pct = round(100 * mean(q_l < 0.05), 2),
      edgeR_QL_calls = sum(q_e < 0.05, na.rm = TRUE), edgeR_QL_pct = round(100 * mean(q_e < 0.05, na.rm = TRUE), 2),
      edgeR_fit = sum(ke), limma_fit = sum(good), median_ctrl_pct = round(100 * median(rowSums(k[, G == -1]) / rowSums(tot[, G == -1])), 1))
    for (nm in c("GxS", "GxB", "BxS", "GxBxS")) {
      Xp <- switch(nm, GxS = G * S, GxB = G * B, BxS = B * S, GxBxS = G * B * S)
      f2 <- eBayes(lmFit(Y[good, ], cbind(1, G = G, B = B, S = S, X = Xp)), trend = log10(d$pass_cpg[good]), robust = TRUE)
      pS <- rep(1, nrow(Y)); pS[good] <- f2$p.value[, "S"]; pX <- rep(1, nrow(Y)); pX[good] <- f2$p.value[, "X"]
      sexr[[paste(ctx, mark, nm)]] <- data.frame(context = ctx, mark = mark, pseudo = nm, n_fit = sum(good),
        S_calls = sum(p.adjust(pS, "BH") < 0.05), X_calls = sum(p.adjust(pX, "BH") < 0.05),
        S_p001 = sum(pS < 0.001), X_p001 = sum(pX < 0.001))
    }
  }
}
geno <- do.call(rbind, geno); sexr <- do.call(rbind, sexr)
print(geno, row.names = FALSE); print(sexr, row.names = FALSE)
write.table(geno, file.path(OUT, "v8e_island_tss_genotype.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sexr, file.path(OUT, "v8e_island_tss_sex.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("end", format(Sys.time(), tz = "UTC"), "UTC\n")
