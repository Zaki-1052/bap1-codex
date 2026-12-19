# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v6_de.R
# Independent differential tests for AC2 and AC5 on the featureCounts matrices (v3), not the
# auditor's parquet counts. Engines: edgeR quasi-likelihood (independent of DiffBind's DESeq2), and
# DESeq2 with DiffBind's library-size size factors (lib / mean(lib), fitType="local") only to compare
# call totals with the lab table.
# Run: conda run --prefix /home/ubuntu/miniconda3/envs/R_env Rscript code/v6_de.R
suppressMessages({library(edgeR); library(DESeq2); library(data.table)})
set.seed(20261219)
V <- "/data2/codex/research/reviews/opus_audit/atac_counts/verify"
S <- "/data2/codex/work/scratch/opus_audit/atac_counts_verify"
FULL <- "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt"
libs <- c(paste0("ATACctrl", 1:6), paste0("ATACmut", 1:6))
geno <- factor(rep(c("ctrl", "mut"), each = 6), levels = c("ctrl", "mut"))
# collection dates from DPA/samplesheets/ATAC_instance.csv (ctrl/mut 1-3 = 250310, 4-6 = 250731);
# 251126 realignment numbering verified by MACS2 fragment totals for 250310 (auditor, identity_counts.tsv)
date <- factor(rep(rep(c("250310", "250731"), each = 3), 2))
readfc <- function(f) {
  x <- fread(f, skip = 1); M <- as.matrix(x[, 7:18]); rownames(M) <- x$Geneid
  stopifnot(all(grepl(paste(libs, collapse = "|"), colnames(x)[7:18])))
  colnames(M) <- libs; M }
R <- readfc(file.path(S, "fc_reads.txt")); Fr <- readfc(file.path(S, "fc_frags.txt"))
lab <- fread(FULL); lab[, rid := paste0("r", 0:(.N - 1))]
stopifnot(identical(lab$rid, rownames(R)), identical(lab$rid, rownames(Fr)))
auto <- !(lab$Peak_Chr %in% c("chrX", "chrY"))
lib <- fread(file.path(V, "results/idxstats_mapped.tsv")); stopifnot(identical(lib$library, libs))
L <- lib$mapped

out <- list()
rec <- function(tag, scale, design, n, sig, lfc, extra = list()) {
  up <- sum(sig & lfc > 0); dn <- sum(sig & lfc < 0)
  out[[length(out) + 1]] <<- data.table(test = tag, scale = scale, design = design, N = n, sig = sum(sig), up = up, down = dn,
    up_share = round(up / (up + dn), 4), median_lfc = round(median(lfc), 4),
    big_up_lfc_gt1 = sum(lfc > 1), big_down_lfc_lt_m1 = sum(lfc < -1),
    big_up_share = round(sum(lfc > 1) / (sum(lfc > 1) + sum(lfc < -1)), 4),
    sig_big_up = sum(sig & lfc > 1), sig_big_down = sum(sig & lfc < -1)) }

# ---------- AC5: DESeq2 as DiffBind runs it, reads vs fragments, all 75,867 and autosomal ----------
deseq_lib <- function(M, Lsz, keep) {
  dds <- DESeqDataSetFromMatrix(M[keep, ], data.frame(row.names = libs, geno = geno), ~geno)
  sizeFactors(dds) <- Lsz / mean(Lsz)
  dds <- estimateDispersions(dds, fitType = "local", quiet = TRUE); dds <- nbinomWaldTest(dds, quiet = TRUE)
  results(dds, contrast = c("geno", "mut", "ctrl")) }
labsig <- lab$FDR < 0.05
for (k in list(list("all", rep(TRUE, nrow(lab))), list("autosomal", auto))) {
  keep <- k[[2]]
  for (cnt in c("reads", "frags")) {
    M <- if (cnt == "reads") R else Fr
    r <- deseq_lib(M, L, keep)
    s <- !is.na(r$padj) & r$padj < 0.05
    rec(paste0("DESeq2_", cnt, "_", k[[1]]), "library size (idxstats mapped)", "~genotype", sum(keep), s, r$log2FoldChange)
    ls <- labsig[keep]; lf <- lab$Fold[keep]
    cat(sprintf("DESeq2 %s %s: sig %d (up %d, down %d); lab sig %d; both sig same sign %d; lab-only %d; new-only %d; r(log2FC, lab Fold)=%.4f\n",
      cnt, k[[1]], sum(s), sum(s & r$log2FoldChange > 0), sum(s & r$log2FoldChange < 0), sum(ls),
      sum(s & ls & sign(r$log2FoldChange) == sign(lf)), sum(ls & !s), sum(s & !ls), cor(r$log2FoldChange, lf)))
    if (cnt == "reads" && k[[1]] == "all") fwrite(data.table(rid = rownames(r), lfc = r$log2FoldChange, padj = r$padj),
      file.path(V, "results/v6_deseq2_reads_all.tsv.gz"))
  }
}

# ---------- AC2: edgeR QL on fragment counts, autosomal, different scales ----------
Fa <- Fr[auto, ]
qlfit <- function(M, nf, design) {
  y <- DGEList(M, lib.size = L, norm.factors = nf)
  fit <- glmQLFit(estimateDisp(y, design), design)
  topTags(glmQLFTest(fit, coef = ncol(design)), n = Inf, sort.by = "none")$table }
d1 <- model.matrix(~geno); d2 <- model.matrix(~date + geno)
yb <- DGEList(Fa, lib.size = L)
nf <- list("library size" = rep(1, 12),
           "TMM on peak counts" = calcNormFactors(yb, method = "TMM")$samples$norm.factors,
           "RLE on peak counts" = calcNormFactors(yb, method = "RLE")$samples$norm.factors)
for (sc in names(nf)) for (dn in c("~genotype", "~date+genotype")) {
  tt <- qlfit(Fa, nf[[sc]], if (dn == "~genotype") d1 else d2)
  rec("edgeR_QL_frags_autosomal", sc, dn, nrow(Fa), tt$FDR < 0.05, tt$logFC) }
nfdt <- data.table(library = libs, date = date, geno = geno, lib_mapped = L,
  nf_TMM = round(nf[["TMM on peak counts"]], 4), nf_RLE = round(nf[["RLE on peak counts"]], 4))
cat("\nnorm factors (relative to library size):\n"); print(nfdt)
for (sc in c("TMM on peak counts", "RLE on peak counts")) {
  v <- log2(nf[[sc]]); cat(sprintf("%s: mean log2 norm factor mut - ctrl = %+.4f\n", sc, mean(v[geno == "mut"]) - mean(v[geno == "ctrl"]))) }

# ---------- per-library offset test (advisor point 1) ----------
keepw <- rowMeans(cpm(Fa, lib.size = L)) > 1   # well-measured peaks
lc <- log2(sweep(Fa[keepw, ] + 0.5, 2, L, "/"))
off <- apply(lc - rowMeans(lc), 2, median)
od <- data.table(library = libs, date = date, geno = geno, offset_libsize = round(off, 4))
print(od)
tst <- function(o, g) { a <- o[g == "mut"]; b <- o[g == "ctrl"]; tt <- t.test(a, b)
  sprintf("mut-ctrl %+.3f (SE %.3f, Welch p %.3g; n %d v %d)", mean(a) - mean(b), sqrt(var(a)/length(a) + var(b)/length(b)), tt$p.value, length(a), length(b)) }
cat("\nPer-library offset on the library-size scale (median over", sum(keepw), "peaks with mean CPM>1):\n")
cat(" pooled:", tst(off, geno), "\n")
for (dd in levels(date)) cat(" date", dd, ":", tst(off[date == dd], geno[date == dd]), "\n")
fwrite(od, file.path(V, "results/v6_library_offsets.tsv"), sep = "\t")

# ---------- per-date fits and held-out sign agreement ----------
dd_res <- list()
for (dd in levels(date)) for (sc in c("library size", "TMM")) {
  j <- date == dd; M <- Fa[, j]; g <- droplevels(geno[j])
  y <- DGEList(M, lib.size = L[j]); if (sc == "TMM") y <- calcNormFactors(y, method = "TMM")
  des <- model.matrix(~g); fit <- glmQLFit(estimateDisp(y, des), des)
  tt <- topTags(glmQLFTest(fit, coef = 2), n = Inf, sort.by = "none")$table
  rec(paste0("edgeR_QL_frags_date", dd), sc, "~genotype (3 v 3)", nrow(M), tt$FDR < 0.05, tt$logFC)
  dd_res[[paste(dd, sc)]] <- tt }
cat("\nHeld-out sign agreement (calls FDR<0.05 at one date; sign of logFC at the other date):\n")
ho <- list()
for (sc in c("library size", "TMM")) for (pr in list(c("250310", "250731"), c("250731", "250310"))) {
  a <- dd_res[[paste(pr[1], sc)]]; b <- dd_res[[paste(pr[2], sc)]]
  for (dir in c("up", "down")) {
    s <- a$FDR < 0.05 & (if (dir == "up") a$logFC > 0 else a$logFC < 0)
    agree <- if (dir == "up") mean(b$logFC[s] > 0) else mean(b$logFC[s] < 0)
    ho[[length(ho) + 1]] <- data.table(scale = sc, select_date = pr[1], score_date = pr[2], direction = dir, n = sum(s), same_sign = round(agree, 4)) }
  ns <- a$FDR >= 0.5
  ho[[length(ho) + 1]] <- data.table(scale = sc, select_date = pr[1], score_date = pr[2], direction = "reference: FDR>=0.5, fraction positive", n = sum(ns), same_sign = round(mean(b$logFC[ns] > 0), 4)) }
ho <- rbindlist(ho); print(ho)
fwrite(ho, file.path(V, "results/v6_heldout_dates.tsv"), sep = "\t")
res <- rbindlist(out); print(res)
fwrite(res, file.path(V, "results/v6_de_summary.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(V, "results/v6_sessionInfo.txt"))
