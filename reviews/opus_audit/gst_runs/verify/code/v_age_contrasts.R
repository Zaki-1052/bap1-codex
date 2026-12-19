# research/reviews/opus_audit/gst_runs/verify/code/v_age_contrasts.R
# Independent DESeq2 check of the GST age-table contrasts (G4).
# Raw counts = exported normalized / per-column factor (computed in v_g4_age.py, saved in scratch).
# Size factors fixed at 1/factor (DiffBind full library size); fitType local; Wald; default results().
# Gate: M0 ~age on all 15 libraries must reproduce the lab FDR<0.05 call labels.
# Then B: 260226 P13 (5) vs 260404 P12 (2); C: 250917 adult (5) vs 250724 P90 (2).
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(TRUE); g <- args[1]
S <- "/data2/codex/work/scratch/opus_audit/gst_runs_verify/"
dpa <- sprintf("/data2/rs_256/workdir/DPA/MeCP2/MeCP2_%s_adultvsyoung/", g)
raw <- as.matrix(read.delim(gzfile(sprintf("%sraw_%s.tsv.gz", S, g)), row.names = 1, check.names = FALSE))
n <- read.csv(sprintf("%sMeCP2_%s_adultvsyoung_normalized_counts.csv", dpa, g), row.names = 1, check.names = FALSE)
lab <- read.delim(sprintf("%sMeCP2_%s_adultvsyoung_diffbind_results.txt", dpa, g))
cols <- colnames(raw)
fac <- sapply(cols, function(cn) { v <- n[[cn]]; min(v[v > 0]) })
stopifnot(max(abs(sweep(raw, 2, fac, "*") - as.matrix(n[, cols]))) < 1e-6)
storage.mode(raw) <- "integer"
key <- paste(n$seqnames, n$start, n$end); keyl <- paste(lab$seqnames, lab$start, lab$end)
labcall <- setNames(ifelse(lab$FDR < .05, -sign(lab$Fold), 0), keyl)[key]   # +1 = adult higher
run <- ifelse(grepl("^P90", cols), "250724", ifelse(grepl("^adult_.*6$", cols), "260404", ifelse(grepl("^adult", cols), "250917", ifelse(grepl("^P13", cols), "260226", "260404"))))
age <- ifelse(grepl("^P1[23]", cols), "young", "adult")
cat(g, "columns:", paste(cols, run, age, sep = ":", collapse = " "), "\n")
fit <- function(keep, grp, lev) {
  cd <- data.frame(grp = factor(grp[keep], levels = lev))
  dds <- DESeqDataSetFromMatrix(raw[, keep], cd, ~grp); sizeFactors(dds) <- 1 / fac[keep]
  dds <- DESeq(dds, fitType = "local", quiet = TRUE)
  r <- results(dds, contrast = c("grp", lev[2], lev[1]))
  ifelse(!is.na(r$padj) & r$padj < .05, sign(r$log2FoldChange), 0)
}
t0 <- Sys.time()
m0 <- fit(rep(TRUE, length(cols)), age, c("young", "adult"))
cat(sprintf("[%s] M0 ~age: calls %d (adult-higher %d, young-higher %d); lab %d (%d/%d); label mismatches %d\n", g, sum(m0 != 0), sum(m0 > 0), sum(m0 < 0),
            sum(labcall != 0), sum(labcall > 0), sum(labcall < 0), sum(m0 != labcall)))
kB <- run %in% c("260226") | (run == "260404" & age == "young")
B <- fit(kB, run, c("260404", "260226"))   # positive = 260226 higher
cat(sprintf("[%s] B 260226 P13 vs 260404 P12: calls %d (260226-higher %d, 260404-higher %d)\n", g, sum(B != 0), sum(B > 0), sum(B < 0)))
kC <- run %in% c("250917", "250724")
C <- fit(kC, run, c("250724", "250917"))   # positive = 250917 higher
cat(sprintf("[%s] C 250917 adult vs 250724 P90: calls %d (250917-higher %d, P90-higher %d)\n", g, sum(C != 0), sum(C > 0), sum(C < 0)))
cat(sprintf("[%s] C calls overlapping lab age calls: same-direction-as-age (P90-higher & adult-higher) %d\n", g, sum(C < 0 & labcall > 0)))
cat("elapsed", format(Sys.time() - t0), "DESeq2", as.character(packageVersion("DESeq2")), "\n")
