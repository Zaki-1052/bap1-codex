# research/reviews/opus_audit/meth_result4/verify/code/v8_island_tss_models.R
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
    f <- eBayes(lmFit(Y, des), trend = log10(d$pass_cpg), robust = TRUE)
    q_l <- p.adjust(f$p.value[, "G"], "BH")
    # edgeR QL
    cnt <- cbind(k, tot - k); colnames(cnt) <- c(paste0("Me", 1:8), paste0("Un", 1:8))
    samp <- factor(rep(1:8, 2)); isMe <- rep(c(1, 0), each = 8)
    X <- model.matrix(~ 0 + samp)
    X <- cbind(X, G = isMe * rep(G, 2), S = isMe * rep(S, 2), B = isMe * rep(B, 2))
    y <- DGEList(cnt, lib.size = rep(colSums(tot), 2))
    fit <- glmQLFit(y, X)
    qt <- glmQLFTest(fit, coef = "G")
    q_e <- p.adjust(qt$table$PValue, "BH")
    geno[[paste(ctx, mark)]] <- data.frame(context = ctx, mark = mark, n = nrow(d),
      limma_asin_calls = sum(q_l < 0.05), limma_asin_pct = round(100 * mean(q_l < 0.05), 2),
      edgeR_QL_calls = sum(q_e < 0.05, na.rm = TRUE), edgeR_QL_pct = round(100 * mean(q_e < 0.05, na.rm = TRUE), 2),
      edgeR_na = sum(is.na(q_e)), median_ctrl_pct = round(100 * median(rowSums(k[, G == -1]) / rowSums(tot[, G == -1])), 1))
    for (nm in c("GxS", "GxB", "BxS", "GxBxS")) {
      Xp <- switch(nm, GxS = G * S, GxB = G * B, BxS = B * S, GxBxS = G * B * S)
      f2 <- eBayes(lmFit(Y, cbind(1, G = G, B = B, S = S, X = Xp)), trend = log10(d$pass_cpg), robust = TRUE)
      sexr[[paste(ctx, mark, nm)]] <- data.frame(context = ctx, mark = mark, pseudo = nm,
        S_calls = sum(p.adjust(f2$p.value[, "S"], "BH") < 0.05), X_calls = sum(p.adjust(f2$p.value[, "X"], "BH") < 0.05),
        S_p001 = sum(f2$p.value[, "S"] < 0.001), X_p001 = sum(f2$p.value[, "X"] < 0.001))
    }
  }
}
geno <- do.call(rbind, geno); sexr <- do.call(rbind, sexr)
print(geno, row.names = FALSE); print(sexr, row.names = FALSE)
write.table(geno, file.path(OUT, "v8_island_tss_genotype.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sexr, file.path(OUT, "v8_island_tss_sex.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("end", format(Sys.time(), tz = "UTC"), "UTC\n")
