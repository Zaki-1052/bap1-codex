# research/reviews/opus_audit/parmar_method/verify/code/s3_limma_check.R
# Independent check (verifier's own code) of PM3: does limma lmFit(~0+time)+eBayes on log2 of the
# S3 "3B late peak regions" length-scaled values reproduce the published Fig 3D adj.P.Val, and is the
# published "log2 FC" the log2 ratio of group means? Does S5B's logFC equal the limma coefficient?
# Usage: Rscript s3_limma_check.R <dir with S3_*.tsv.gz>
suppressPackageStartupMessages({library(limma); library(edgeR)})
d <- commandArgs(TRUE)[1]
b <- read.delim(file.path(d, "S3_3B_late_peak_regions.tsv.gz"), check.names = FALSE)
p <- read.delim(file.path(d, "S3_3D.tsv.gz"), check.names = FALSE)
s5 <- read.delim(file.path(d, "S3_S5B.tsv.gz"), check.names = FALSE)
stopifnot(identical(b$Coordinate, p$Coordinate))
X <- as.matrix(b[, -1]); time <- factor(rep(c("early", "late"), each = 4))
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "; rows", nrow(X), "; zeros", sum(X == 0), "in", sum(rowSums(X == 0) > 0), "rows\n")
des <- model.matrix(~0 + time); colnames(des) <- levels(time)
ct <- makeContrasts(late - early, levels = des)
fitY <- function(Y, trend = FALSE) {
  f <- eBayes(contrasts.fit(lmFit(Y, des), ct), trend = trend)
  topTable(f, number = Inf, sort.by = "none", adjust.method = "BH")
}
pub_sig <- p$adj.P.Val < 0.05
cmp <- function(tt, name) {
  s <- tt$adj.P.Val < 0.05
  data.frame(candidate = name, agree = mean(s == pub_sig, na.rm = TRUE), n_sig = sum(s, na.rm = TRUE),
             n_pub_sig = sum(pub_sig), max_abs_dadjP = max(abs(tt$adj.P.Val - p$adj.P.Val), na.rm = TRUE),
             median_abs_dadjP = median(abs(tt$adj.P.Val - p$adj.P.Val), na.rm = TRUE))
}
Y <- log2(X); Y[!is.finite(Y)] <- NA
out <- list(cmp(fitY(Y), "log2(x), nonfinite->NA, eBayes"), cmp(fitY(Y, TRUE), "log2(x), trend=TRUE"),
            cmp(fitY(log2(X + 1)), "log2(x+1)"),
            cmp(fitY(cpm(X, log = TRUE)), "edgeR cpm(log) library size"),
            cmp(fitY(cpm(calcNormFactors(DGEList(X)), log = TRUE)), "edgeR TMM cpm(log)"))
R <- do.call(rbind, out); print(R, row.names = FALSE)
tt <- fitY(Y)
fc_ratio <- log2(rowMeans(X[, 5:8]) / rowMeans(X[, 1:4]))
cat("published 3D 'log2 FC' minus log2(mean late/mean early): max abs", max(abs(p[["log2 FC"]] - fc_ratio)), "\n")
cat("published 3D 'log2 FC' minus limma coefficient: median abs", median(abs(p[["log2 FC"]] - tt$logFC), na.rm = TRUE),
    "max abs", max(abs(p[["log2 FC"]] - tt$logFC), na.rm = TRUE), "\n")
m <- match(p$Coordinate, s5$Coordinate)
cat("S5B rows matched to 3D:", sum(!is.na(m)), "; identical adj.P on shared rows:", sum(s5$adj.P.Val[m] == p$adj.P.Val), "\n")
cat("S5B logFC minus limma coef: max abs", max(abs(s5$logFC[m] - tt$logFC), na.rm = TRUE), "\n")
cat("S5B logFC minus 3D log2 FC: median abs", median(abs(s5$logFC[m] - p[["log2 FC"]])), "max abs", max(abs(s5$logFC[m] - p[["log2 FC"]])), "\n")
cat("3D calls: down", sum(pub_sig & p[["log2 FC"]] < 0), "up", sum(pub_sig & p[["log2 FC"]] > 0),
    "; with 1.5x: down", sum(pub_sig & p[["log2 FC"]] <= -log2(1.5)), "up", sum(pub_sig & p[["log2 FC"]] >= log2(1.5)), "\n")
cat("limma", as.character(packageVersion("limma")), "edgeR", as.character(packageVersion("edgeR")), "\n")
