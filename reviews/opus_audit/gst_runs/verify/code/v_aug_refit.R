# research/reviews/opus_audit/gst_runs/verify/code/v_aug_refit.R
# Independent DESeq2 refit of the Aug adult GST genotype contrast (mut vs ctrl) from the exported
# normalized counts. Raw = normalized / factor (factor = smallest positive value / k, k in 1..3, integral).
# Size factors fixed at 1/factor (reproduces DiffBind full-library-size normalization).
# Step 1: find the design / filtering that reproduces the lab's 8,248 FDR<0.05 calls.
# Step 2: drop each of the 14 libraries in turn; report calls, retained same-sign, reversed.
suppressPackageStartupMessages(library(DESeq2))
dpa <- "/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/"
n <- read.csv(paste0(dpa, "260806_MeCP2_adult_filtered_final_normalized_counts.csv"), row.names = 1, check.names = FALSE)
res_lab <- read.delim(paste0(dpa, "260806_MeCP2_adult_filtered_final_diffbind_results.txt"))
cols <- colnames(n)[6:ncol(n)]
fac <- sapply(cols, function(cn) { v <- n[[cn]]; f0 <- min(v[v > 0])
  for (k in 1:3) { r <- v / (f0 / k); if (max(abs(r - round(r))) < 1e-6) return(f0 / k) }; stop("no factor ", cn) })
raw <- round(sweep(as.matrix(n[, cols]), 2, fac, "/")); storage.mode(raw) <- "integer"
key <- paste(n$seqnames, n$start, n$end); keyl <- paste(res_lab$seqnames, res_lab$start, res_lab$end)
stopifnot(all(keyl %in% key), length(unique(key)) == nrow(n))
lab_call <- setNames(ifelse(res_lab$FDR < 0.05, sign(res_lab$Fold), 0), keyl)[key]
cat("lab calls:", sum(lab_call != 0), "up", sum(lab_call > 0), "down", sum(lab_call < 0), "\n")
geno <- factor(ifelse(grepl("mut", cols), "mut", "ctrl"), levels = c("ctrl", "mut"))
run <- factor(ifelse(cols %in% c("S47ctrl1", "S48mut1", "S49ctrl2", "S50mut2"), "250724", "250917"))
fit <- function(keep, design, indf) {
  cd <- data.frame(geno = droplevels(geno[keep]), run = droplevels(run[keep]))
  dds <- DESeqDataSetFromMatrix(raw[, keep], cd, design)
  sizeFactors(dds) <- 1 / fac[keep]
  dds <- DESeq(dds, fitType = "local", quiet = TRUE)
  r <- results(dds, contrast = c("geno", "mut", "ctrl"), independentFiltering = indf)
  ifelse(!is.na(r$padj) & r$padj < 0.05, sign(r$log2FoldChange), 0)
}
all14 <- rep(TRUE, length(cols))
best <- NULL
for (cfg in list(list(~geno, TRUE), list(~geno, FALSE), list(~run + geno, TRUE))) {
  cl <- fit(all14, cfg[[1]], cfg[[2]])
  cat(sprintf("design %s indFilter %s: calls %d (up %d down %d); agreement with lab call labels %.5f; mismatched regions %d\n",
              deparse(cfg[[1]]), cfg[[2]], sum(cl != 0), sum(cl > 0), sum(cl < 0), mean(cl == lab_call), sum(cl != lab_call)))
  if (is.null(best) && sum(cl != lab_call) == 0) best <- cfg
}
if (is.null(best)) { cat("no exact reproduction; using ~geno, independentFiltering=TRUE\n"); best <- list(~geno, TRUE) }
ref <- fit(all14, best[[1]], best[[2]])
out <- data.frame()
for (i in seq_along(cols)) {
  keep <- all14; keep[i] <- FALSE
  cl <- fit(keep, best[[1]], best[[2]])
  out <- rbind(out, data.frame(dropped = cols[i], calls = sum(cl != 0), up = sum(cl > 0), down = sum(cl < 0),
                               retained_same_sign = sum(cl != 0 & cl == ref), reversed = sum(cl != 0 & ref != 0 & cl != ref),
                               frac_retained = sum(cl != 0 & cl == ref) / sum(ref != 0)))
  cat(sprintf("drop %-9s calls %5d retained %5d (%.3f) reversed %d\n", cols[i], sum(cl != 0), sum(cl != 0 & cl == ref), sum(cl != 0 & cl == ref) / sum(ref != 0), sum(cl != 0 & ref != 0 & cl != ref)))
}
write.table(out, "/data2/codex/research/reviews/opus_audit/gst_runs/verify/results/v_aug_drop_one.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("DESeq2", as.character(packageVersion("DESeq2")), "\n")
