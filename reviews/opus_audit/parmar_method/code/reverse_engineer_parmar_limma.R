# research/reviews/opus_audit/parmar_method/code/reverse_engineer_parmar_limma.R
# Which "edgeR and limma" procedure reproduces the published Parmar et al. 2025
# (PLOS Genet, doi 10.1371/journal.pgen.1011843) Fig 3D volcano?
#
# Input: S3 Table sheets exported to TSV (per-sample length-scaled H2AK119ub
# abundance in late H3K27me3 peak regions, "3B late peak regions"; and the
# published "log2 FC" and "adj.P.Val" of "3D"; rows in identical order).
# For each candidate procedure we compute the BH-adjusted p-values and compare
# them with the published ones (max absolute difference, correlation of
# log10 p, agreement of calls at adj.P < 0.05).
#
# Usage: Rscript reverse_engineer_parmar_limma.R <values.tsv> <published.tsv> <out.tsv>

suppressPackageStartupMessages({ library(limma); library(edgeR) })
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
vals <- read.delim(args[1], check.names = FALSE)
pub <- read.delim(args[2], check.names = FALSE)
stopifnot(identical(vals[[1]], pub[[1]]))
x <- as.matrix(vals[, -1]); rownames(x) <- vals[[1]]
grp <- factor(ifelse(grepl("late", colnames(x)), "late", "early"), levels = c("early", "late"))
cat("groups:", as.character(grp), "\n")
pub_fc <- pub[[2]]; pub_p <- pub[[3]]
design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
cm <- makeContrasts(late - early, levels = design)

fit_log <- function(m, trend = FALSE, robust = FALSE) {
  f <- lmFit(m, design); f <- contrasts.fit(f, cm); f <- eBayes(f, trend = trend, robust = robust)
  topTable(f, number = Inf, sort.by = "none")
}
compare <- function(name, tt) {
  p <- tt$adj.P.Val; fc <- tt$logFC
  ok <- is.finite(p) & is.finite(pub_p)
  data.frame(candidate = name, n = sum(ok),
             max_abs_adjP_diff = max(abs(p[ok] - pub_p[ok])),
             cor_log10_adjP = cor(log10(p[ok]), log10(pub_p[ok])),
             calls_agree_0.05 = mean((p[ok] < 0.05) == (pub_p[ok] < 0.05)),
             n_sig_candidate = sum(p[ok] < 0.05), n_sig_published = sum(pub_p[ok] < 0.05),
             max_abs_logFC_vs_pub = max(abs(fc[ok] - pub_fc[ok])))
}
res <- list()
# A: log2 of values; zeros -> NA (lmFit drops them per row)
xa <- log2(x); xa[!is.finite(xa)] <- NA
res[["log2(x), zeros NA"]] <- compare("log2(x), zeros NA", fit_log(xa))
res[["log2(x), zeros NA, trend"]] <- compare("log2(x), zeros NA, trend", fit_log(xa, trend = TRUE))
# B: log2(x + 1)
res[["log2(x+1)"]] <- compare("log2(x+1)", fit_log(log2(x + 1)))
res[["log2(x+1), trend"]] <- compare("log2(x+1), trend", fit_log(log2(x + 1), trend = TRUE))
# C: edgeR cpm(log=TRUE), library size = column sums, no TMM
y <- DGEList(counts = x)
res[["cpm log, libsize"]] <- compare("cpm log, libsize", fit_log(cpm(y, log = TRUE)))
res[["cpm log, libsize, trend"]] <- compare("cpm log, libsize, trend", fit_log(cpm(y, log = TRUE), trend = TRUE))
# D: TMM then cpm log
yt <- calcNormFactors(y)
res[["cpm log, TMM"]] <- compare("cpm log, TMM", fit_log(cpm(yt, log = TRUE)))
res[["cpm log, TMM, trend"]] <- compare("cpm log, TMM, trend", fit_log(cpm(yt, log = TRUE), trend = TRUE))
# E: voom, with and without TMM
for (nm in c("voom libsize", "voom TMM")) {
  yy <- if (nm == "voom TMM") yt else y
  v <- voom(yy, design)
  f <- eBayes(contrasts.fit(lmFit(v, design), cm))
  res[[nm]] <- compare(nm, topTable(f, number = Inf, sort.by = "none"))
}
out <- do.call(rbind, res)
print(out, digits = 4)
write.table(out, args[3], sep = "\t", quote = FALSE, row.names = FALSE)
cat("TMM norm factors:", round(yt$samples$norm.factors, 4), "\n")
cat("column sums:", colSums(x), "\n")
sessionInfo()

# --- Added 19:45 UTC (advisor): exactness of the zero handling ---
# F: drop rows containing any zero before lmFit (the 6 zero cells)
keep <- rowSums(x <= 0) == 0
cat("rows with any zero:", sum(!keep), "\n")
ff <- eBayes(contrasts.fit(lmFit(log2(x[keep, ]), design), cm))
ttF <- topTable(ff, number = Inf, sort.by = "none")
pF <- p.adjust(ttF$P.Value, "BH")
cat("drop-zero rows: max |adjP - published| over kept rows =",
    max(abs(ttF$adj.P.Val - pub_p[keep])), "; n sig", sum(ttF$adj.P.Val < 0.05), "vs published", sum(pub_p[keep] < 0.05), "\n")
# G: log2 with -Inf kept (limma treats non-finite as missing)
fg <- suppressWarnings(eBayes(contrasts.fit(lmFit(log2(x), design), cm)))
ttG <- topTable(fg, number = Inf, sort.by = "none")
cat("-Inf kept: max |adjP - published| =", max(abs(ttG$adj.P.Val - pub_p), na.rm = TRUE), "\n")
# where are the residual differences of candidate A?
ttA <- fit_log(xa)
d <- abs(ttA$adj.P.Val - pub_p)
cat("candidate A: rows with |diff|>1e-6:", sum(d > 1e-6), "; of which rows with a zero:", sum(d > 1e-6 & !keep), "\n")
cat("candidate A: quantiles of |diff|:", signif(quantile(d, c(.5, .9, .99, 1)), 3), "\n")
cat("published log2 FC equals log2(mean late / mean early): max abs diff =",
    max(abs(log2(rowMeans(x[, grp == "late"]) / rowMeans(x[, grp == "early"])) - pub_fc)), "\n")

# --- Added 20:45 UTC: is the residual from BH run over all 15,809 S5B rows? ---
# 3D adj.P equals S5B adj.P exactly on the 15,790 shared rows (logs/provenance_checks.log),
# so BH was applied over 15,809 tests. The 19 extra rows' raw p-values are not in S3;
# bracket them with p = 1 and with p = their published S5B adj.P (an upper bound on raw p
# is not available; adj.P >= raw p, so using adj.P as raw p is a conservative large-p proxy).
s5_file <- sub("parmar_3D", "parmar_S5B", args[2])
if (file.exists(s5_file)) {
  s5 <- read.delim(s5_file, check.names = FALSE)
  extra <- s5[!(s5[[1]] %in% pub[[1]]), ]
  cat("S5B rows not in 3D:", nrow(extra), "; their published adj.P range:", signif(range(extra[[3]]), 3), "\n")
  for (fill in c("p=1", "p=S5B adj.P")) {
    pe <- if (fill == "p=1") rep(1, nrow(extra)) else extra[[3]]
    adj <- p.adjust(c(ttA$P.Value, pe), "BH")[seq_len(nrow(ttA))]
    cat("BH over", length(pe) + nrow(ttA), "tests (", fill, "): max |adjP - published| =", signif(max(abs(adj - pub_p)), 3), "\n")
  }
} else cat("S5B export not found:", s5_file, "\n")
