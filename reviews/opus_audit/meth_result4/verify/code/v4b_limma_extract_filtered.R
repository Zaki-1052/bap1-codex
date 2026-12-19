# research/reviews/opus_audit/meth_result4/verify/code/v4b_limma_extract_filtered.R
# v4b: v4 with zero-residual-variance rows (e.g. 0.000 in all pools) excluded from
# the fit and kept in BH with p = 1. v4 kept them, which collapses the eBayes prior
# in islands, TSS and promoters (v4 island/TSS results are superseded).
# Independent pool-level genotype and sex tests from the LAB regional-frac
# extracts (not the auditor's count rebuild). limma on arcsine-sqrt fractions,
# rows = features tested in the archived DMR BEDs, autosomes only, robust eBayes
# with trend on log10(num_contexts) from the BED. Design ~ G + S + B for the
# genotype call fraction; sex calibration with designs [1,G,B,S,X] where X is one
# of the four interaction pseudo-factors (same null distribution as S).
suppressMessages({library(limma)})
cat("start", format(Sys.time(), tz = "UTC"), "UTC\n")
RES <- "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results"
OUT <- "/data2/codex/research/reviews/opus_audit/meth_result4/verify/results"
meta <- read.delim("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/metadata.tsv")
EX <- c(genes = "gencode.vM25.mouse.genes.annotation/Extract_20260402_190326",
        shores = "gencode.vM25.mouse.cpg_shores.annotation/Extract_20260402_190138",
        shelves = "gencode.vM25.mouse.cpg_shelves.annotation/Extract_20260402_185949",
        promoters = "gencode.vM25.mouse.promoters.annotation/Extract_20260402_190513",
        islands = "gencode.vM25.mouse.cpg_islands.annotation/Extract_20260402_185802",
        tss = "gencode.vM25.mouse.tss_region.annotation/Extract_20260402_190700")
DM <- c(genes = "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818",
        shores = "gencode.vM25.mouse.cpg_shores.annotation/DMR_20260402_191531",
        shelves = "gencode.vM25.mouse.cpg_shelves.annotation/DMR_20260402_191227",
        promoters = "gencode.vM25.mouse.promoters.annotation/DMR_20260402_192045",
        islands = "gencode.vM25.mouse.cpg_islands.annotation/DMR_20260402_191006",
        tss = "gencode.vM25.mouse.tss_region.annotation/DMR_20260402_192302")
auto <- as.character(1:19)
res <- list(); sexres <- list()
for (ctx in names(EX)) for (mark in c("mc", "hmc")) {
  f <- Sys.glob(file.path(RES, EX[[ctx]], sprintf("Extract_%s_regional-frac_*.tsv.gz", mark)))
  stopifnot(length(f) == 1)
  x <- read.delim(f, check.names = FALSE, colClasses = c(Chromosome = "character"))
  cols <- grep(sprintf("_num_%s_region_frac$", mark), names(x), value = TRUE)
  ids <- sub(sprintf("_num_%s_region_frac$", mark), "", cols)
  m <- meta[match(ids, meta$sample_id), ]
  stopifnot(!anyNA(m$sample_id))
  b <- read.delim(Sys.glob(file.path(RES, DM[[ctx]], sprintf("DMR_%s_control__mutant_*.bed", mark))),
                  colClasses = c(Chromosome = "character"))
  b <- b[b$Chromosome %in% auto, ]
  key_b <- paste(b$Chromosome, b$Start, b$End); key_x <- paste(x$Chromosome, x$Start, x$End)
  b <- b[!duplicated(key_b), ]; key_b <- paste(b$Chromosome, b$Start, b$End)
  x <- x[!duplicated(key_x), ]; key_x <- paste(x$Chromosome, x$Start, x$End)
  i <- match(key_b, key_x)
  Y <- as.matrix(x[i, cols])
  ok <- !is.na(i) & rowSums(is.na(Y)) == 0
  Y <- asin(sqrt(pmin(pmax(Y[ok, , drop = FALSE], 0), 1)))
  ncpg <- log10(b$num_contexts[ok])
  G <- ifelse(m$condition == "mutant", 1, -1); S <- ifelse(m$sex == "male", 1, -1); B <- ifelse(m$batch == 2, 1, -1)
  d <- cbind(Int = 1, G = G, S = S, B = B)
  good <- apply(Y, 1, var) > 1e-12
  fit <- eBayes(lmFit(Y[good, ], d), trend = ncpg[good], robust = TRUE)
  pv <- matrix(1, nrow(Y), 4, dimnames = list(NULL, colnames(d))); pv[good, ] <- fit$p.value
  cf <- matrix(0, nrow(Y), 4, dimnames = list(NULL, colnames(d))); cf[good, ] <- fit$coef
  qg <- p.adjust(pv[, "G"], "BH")
  qs <- p.adjust(pv[, "S"], "BH")
  res[[paste(ctx, mark)]] <- data.frame(context = ctx, mark = mark, tested_unique = nrow(b), used = sum(ok),
    G_calls = sum(qg < 0.05), G_pct = round(100 * mean(qg < 0.05), 2), G_up = sum(qg < 0.05 & cf[, "G"] > 0), n_fit = sum(good),
    S_calls_main = sum(qs < 0.05), B_calls_main = sum(p.adjust(pv[, "B"], "BH") < 0.05))
  for (nm in c("GxS", "GxB", "BxS", "GxBxS")) {
    X <- switch(nm, GxS = G * S, GxB = G * B, BxS = B * S, GxBxS = G * B * S)
    d2 <- cbind(Int = 1, G = G, B = B, S = S, X = X)
    f2 <- eBayes(lmFit(Y[good, ], d2), trend = ncpg[good], robust = TRUE)
    pS <- rep(1, nrow(Y)); pS[good] <- f2$p.value[, "S"]; pX <- rep(1, nrow(Y)); pX[good] <- f2$p.value[, "X"]
    sexres[[paste(ctx, mark, nm)]] <- data.frame(context = ctx, mark = mark, pseudo = nm,
      S_calls = sum(p.adjust(pS, "BH") < 0.05), X_calls = sum(p.adjust(pX, "BH") < 0.05),
      S_p001 = sum(pS < 0.001), X_p001 = sum(pX < 0.001))
  }
}
res <- do.call(rbind, res); sexres <- do.call(rbind, sexres)
write.table(res, file.path(OUT, "v4b_limma_extract_genotype.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sexres, file.path(OUT, "v4b_limma_extract_sex.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res, row.names = FALSE)
print(sexres, row.names = FALSE)
cat("end", format(Sys.time(), tz = "UTC"), "UTC\n")
