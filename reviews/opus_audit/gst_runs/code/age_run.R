# research/reviews/opus_audit/gst_runs/code/age_run.R
# How far is age confounded with sequencing run in the lab's MeCP2-GST
# adult-vs-young DiffBind contrasts (DPA/MeCP2/MeCP2_{ctrl,mut}_adultvsyoung)?
#
# Raw counts were recovered exactly from the lab's normalized-count export
# (code/age_raw_counts.py). DESeq2 is set up as DiffBind 3.16 does it:
# fixed size factors from full library size, estimateDispersions(fitType =
# "local"), nbinomWaldTest, results() with default independent filtering. The
# lab's Fold is the ashr-shrunk LFC; padj is unaffected by shrinkage. Here LFC
# is the unshrunk MLE, oriented adult minus young (positive = more in adult).
#
# Models per genotype (15 libraries: adults 250724 x2 P90, 250917 x5,
# 260404 x1; young 260226 x5 P13, 260404 x2 P12):
#   M0  ~ age, all 15                 (reproduces the lab contrast)
#   M1  ~ run + age, all 15           (age identified only within run 260404)
#   A   250917 adult x5 vs 260404 P12 x2       ~ group (age + run)
#   B   260226 P13 x5  vs 260404 P12 x2        ~ group (run; ages one day apart)
#   C   250917 adult x5 vs 250724 P90 x2       ~ group (run; both adult)
#   D   250917 adult x5 vs 260226 P13 x5       ~ group (age + run)
#   W   260404 adult x1 vs 260404 P12 x2: descriptive log2 ratio of normalized
#       means (+1 pseudocount), no test.
# Usage: Rscript age_run.R <genotype ctrl|mut>
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
geno <- args[1]
stopifnot(geno %in% c("ctrl", "mut"))
here <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
scr <- "/data2/codex/work/scratch/opus_audit/gst_runs"
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "start", geno, "\n")
raw <- read.delim(gzfile(file.path(scr, sprintf("age_%s_raw.tsv.gz", geno))), check.names = FALSE)
smp <- read.delim(file.path(here, "results", "age_samples.tsv"))
smp <- smp[smp$genotype == geno, ]
cnt <- as.matrix(raw[, smp$column])
storage.mode(cnt) <- "integer"
lab <- read.delim(sprintf("/data2/rs_256/workdir/DPA/MeCP2/MeCP2_%s_adultvsyoung/MeCP2_%s_adultvsyoung_diffbind_results.txt", geno, geno))
key_raw <- paste(raw$seqnames, raw$start, raw$end)
key_lab <- paste(lab$seqnames, lab$start, lab$end)
stopifnot(!anyDuplicated(key_raw), setequal(key_raw, key_lab))
lab <- lab[match(key_raw, key_lab), ]
# Orientation of the lab Fold: compare with Conc_adult - Conc_young.
or <- mean(sign(lab$Fold) == sign(lab$Conc_adult - lab$Conc_young))
cat("lab Fold sign agrees with Conc_adult - Conc_young in", round(or, 4), "of regions\n")
lab_lfc_adult <- if (or > 0.5) lab$Fold else -lab$Fold
lab_call <- ifelse(lab$FDR < 0.05, sign(lab_lfc_adult), 0)
cat("lab calls (FDR<.05): adult-higher", sum(lab_call == 1), "young-higher", sum(lab_call == -1), "\n")
# DiffBind's own normalization: normalized = raw * factor, so size factor = 1/factor.
sf_all <- (1 / smp$diffbind_factor) / mean(1 / smp$diffbind_factor)
names(sf_all) <- smp$column

fit <- function(cols, cd, design, contrast) {
  dds <- DESeqDataSetFromMatrix(cnt[, cols, drop = FALSE], cd, design)
  sizeFactors(dds) <- sf_all[cols]
  dds <- estimateDispersions(dds, fitType = "local", quiet = TRUE)
  dds <- nbinomWaldTest(dds, quiet = TRUE)
  r <- results(dds, contrast = contrast)
  r$padj[is.na(r$padj)] <- 1
  r$pvalue[is.na(r$pvalue)] <- 1
  as.data.frame(r)
}
summ <- function(name, r, sign_flip = 1) {
  lfc <- sign_flip * r$log2FoldChange
  call <- ifelse(r$padj < 0.05, sign(lfc), 0)
  ok <- is.finite(lfc)
  data.frame(genotype = geno, model = name, n_regions = nrow(r),
             calls = sum(call != 0), calls_pos = sum(call == 1), calls_neg = sum(call == -1),
             median_lfc = median(lfc[ok]), sd_lfc = sd(lfc[ok]),
             r_with_lab_fold = cor(lfc[ok], lab_lfc_adult[ok]),
             sign_agree_at_lab_calls = mean(sign(lfc[ok & lab_call != 0]) == lab_call[ok & lab_call != 0]),
             frac_lab_calls_called_same = sum(call == lab_call & lab_call != 0) / sum(lab_call != 0))
}
age <- factor(smp$age, levels = c("young", "adult"))
run <- factor(smp$run)
out <- list(); per <- data.frame(seqnames = raw$seqnames, start = raw$start, end = raw$end,
                                 lab_lfc_adult = lab_lfc_adult, lab_fdr = lab$FDR)
# M0
cd <- data.frame(row.names = smp$column, age = age)
r0 <- fit(smp$column, cd, ~ age, c("age", "adult", "young"))
cat("M0 calls", sum(r0$padj < 0.05), "lab", sum(lab$FDR < 0.05),
    "agreement of call status", mean((r0$padj < 0.05) == (lab$FDR < 0.05)),
    "max |padj diff|", max(abs(r0$padj - lab$FDR)), "\n")
out[["M0"]] <- summ("M0 ~age (lab reproduction)", r0)
per$M0_lfc <- r0$log2FoldChange; per$M0_padj <- r0$padj
# M1
cd1 <- data.frame(row.names = smp$column, age = age, run = run)
mm <- model.matrix(~ run + age, cd1)
cat("M1 design rank", qr(mm)$rank, "of", ncol(mm), "\n")
r1 <- fit(smp$column, cd1, ~ run + age, c("age", "adult", "young"))
out[["M1"]] <- summ("M1 ~run+age (age within 260404 only)", r1)
per$M1_lfc <- r1$log2FoldChange; per$M1_padj <- r1$padj
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "M0 M1 done\n")
# Subset contrasts. "pos" group listed first: LFC = pos - neg.
subsets <- list(
  A = list(pos = smp$run == "250917", neg = smp$run == "260404" & smp$age == "young", label = "A 250917 adult x5 vs 260404 P12 x2 (age+run)"),
  B = list(pos = smp$run == "260226", neg = smp$run == "260404" & smp$age == "young", label = "B 260226 P13 x5 vs 260404 P12 x2 (run, same age)"),
  C = list(pos = smp$run == "250917", neg = smp$run == "250724", label = "C 250917 adult x5 vs 250724 P90 x2 (run, both adult)"),
  D = list(pos = smp$run == "250917", neg = smp$run == "260226", label = "D 250917 adult x5 vs 260226 P13 x5 (age+run)"))
for (nm in names(subsets)) {
  s <- subsets[[nm]]
  cols <- smp$column[s$pos | s$neg]
  grp <- factor(ifelse(s$pos[s$pos | s$neg], "pos", "neg"), levels = c("neg", "pos"))
  r <- fit(cols, data.frame(row.names = cols, grp = grp), ~ grp, c("grp", "pos", "neg"))
  out[[nm]] <- summ(s$label, r)
  per[[paste0(nm, "_lfc")]] <- r$log2FoldChange; per[[paste0(nm, "_padj")]] <- r$padj
  cat(format(Sys.time(), tz = "UTC", usetz = TRUE), nm, "done: calls", sum(r$padj < 0.05), "\n")
}
# W: within-run descriptive ratio.
norm <- sweep(cnt, 2, sf_all, "/")
ad <- smp$column[smp$run == "260404" & smp$age == "adult"]
yg <- smp$column[smp$run == "260404" & smp$age == "young"]
w <- log2(norm[, ad] + 1) - log2(rowMeans(norm[, yg, drop = FALSE]) + 1)
per$W_log2ratio <- w
expr <- rowMeans(norm) >= 10
wsum <- data.frame(genotype = geno,
  set = c("all regions", "mean norm count >= 10", "lab adult-higher calls", "lab young-higher calls", "M1 adult-higher calls", "M1 young-higher calls"),
  n = c(length(w), sum(expr), sum(lab_call == 1), sum(lab_call == -1), sum(r1$padj < .05 & r1$log2FoldChange > 0), sum(r1$padj < .05 & r1$log2FoldChange < 0)),
  frac_W_positive = c(mean(w > 0), mean(w[expr] > 0), mean(w[lab_call == 1] > 0), mean(w[lab_call == -1] > 0),
                      mean(w[r1$padj < .05 & r1$log2FoldChange > 0] > 0), mean(w[r1$padj < .05 & r1$log2FoldChange < 0] > 0)),
  median_W = c(median(w), median(w[expr]), median(w[lab_call == 1]), median(w[lab_call == -1]),
               median(w[r1$padj < .05 & r1$log2FoldChange > 0]), median(w[r1$padj < .05 & r1$log2FoldChange < 0])),
  slope_W_on_labfold = c(coef(lm(w ~ lab_lfc_adult))[2], coef(lm(w[expr] ~ lab_lfc_adult[expr]))[2], NA, NA, NA, NA),
  r_W_labfold = c(cor(w, lab_lfc_adult), cor(w[expr], lab_lfc_adult[expr]), NA, NA, NA, NA))
# Same-age cross-run null scale versus age contrast at the lab's called regions.
cmp <- do.call(rbind, lapply(c("A", "B", "C", "D"), function(nm) {
  x <- per[[paste0(nm, "_lfc")]]
  data.frame(genotype = geno, model = nm,
             sd_lfc_all = sd(x[expr], na.rm = TRUE),
             median_abs_lfc_all = median(abs(x[expr]), na.rm = TRUE),
             median_abs_lfc_at_lab_calls = median(abs(x[lab_call != 0]), na.rm = TRUE))
}))
res <- do.call(rbind, out)
dir.create(file.path(here, "results"), showWarnings = FALSE)
write.table(res, file.path(here, "results", sprintf("age_run_models_%s.tsv", geno)), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(wsum, file.path(here, "results", sprintf("age_run_within260404_%s.tsv", geno)), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cmp, file.path(here, "results", sprintf("age_run_scale_%s.tsv", geno)), sep = "\t", quote = FALSE, row.names = FALSE)
gz <- gzfile(file.path(scr, sprintf("age_run_per_region_%s.tsv.gz", geno)), "w")
write.table(per, gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
print(res, row.names = FALSE); print(wsum, row.names = FALSE); print(cmp, row.names = FALSE)
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "done\n")
print(sessionInfo())
