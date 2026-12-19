# research/reviews/opus_audit/gst_young/code/de_lib.R
# Shared functions: DiffBind-equivalent DESeq2 test and edgeR QL tests on fixed region counts.
suppressMessages({library(DESeq2); library(edgeR); library(data.table)})

SCR <- "/data2/codex/work/scratch/opus_audit/gst_young"
RES <- "/data2/codex/research/reviews/opus_audit/gst_young/results"

load_lib <- function() {
  lib <- fread(file.path(RES, "library_table.tsv"), colClasses = list(character = "batch"))
  lib[, grp := paste0(stage, "_", batch)]
  lib[]
}

load_counts <- function(set, filt = "q15") {
  M <- fread(file.path(SCR, sprintf("counts_%s_%s.tsv.gz", set, filt)))
  rid <- M$rid; M[, rid := NULL]
  X <- as.matrix(M); rownames(X) <- rid
  storage.mode(X) <- "integer"
  X
}

# DiffBind 3.16 defaults with DESeq2: size factors = full library size / mean(full library size);
# rows with max count < 1 dropped (filter.val = 1, filter.fun = max); estimateDispersions(fitType = "local");
# nbinomWaldTest; results() with default independent filtering; NA padj set to 1.
deseq_lab <- function(X, libsize, geno, extra = NULL) {
  keep <- apply(X, 1, max) >= 1
  X <- X[keep, , drop = FALSE]
  cd <- data.frame(geno = factor(geno, levels = c("ctrl", "mut")))
  if (!is.null(extra)) cd$run <- factor(extra)
  des <- if (is.null(extra)) ~geno else ~run + geno
  dds <- DESeqDataSetFromMatrix(X, cd, des)
  sizeFactors(dds) <- libsize / mean(libsize)
  dds <- suppressMessages(estimateDispersions(dds, fitType = "local", quiet = TRUE))
  dds <- nbinomWaldTest(dds, quiet = TRUE)
  r <- results(dds, name = "geno_mut_vs_ctrl")
  p <- r$padj; p[is.na(p)] <- 1
  data.table(rid = rownames(X), baseMean = r$baseMean, lfc = r$log2FoldChange, stat = r$stat,
             pvalue = r$pvalue, padj = p)
}

# edgeR quasi-likelihood. norm = "lib": full library sizes, no extra factors.
# norm = "TMM": TMM factors computed on region counts with region-count library sizes (reads in peaks).
edger_ql <- function(X, libsize, design, coefs = NULL, contrasts = NULL, norm = "lib", group = NULL) {
  if (norm == "lib") {
    y <- DGEList(X, lib.size = libsize)
  } else {
    y <- DGEList(X)
    y <- calcNormFactors(y, method = "TMM")
  }
  keep <- filterByExpr(y, design = design)
  y <- y[keep, , keep.lib.sizes = TRUE]
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design, robust = TRUE)
  out <- list(common_disp = y$common.dispersion, n_tested = nrow(y), prior_df = mean(fit$df.prior))
  tests <- list()
  if (!is.null(coefs)) for (nm in names(coefs)) tests[[nm]] <- glmQLFTest(fit, coef = coefs[[nm]])
  if (!is.null(contrasts)) for (nm in names(contrasts)) tests[[nm]] <- glmQLFTest(fit, contrast = contrasts[[nm]])
  out$tables <- lapply(tests, function(t) {
    tt <- topTags(t, n = Inf, sort.by = "none")$table
    data.table(rid = rownames(tt), logFC = tt$logFC, logCPM = tt$logCPM, F = tt$F, pvalue = tt$PValue, FDR = tt$FDR)
  })
  out
}

ncalls <- function(p, lfc, th = 0.05) c(n = sum(p < th), up = sum(p < th & lfc > 0), down = sum(p < th & lfc < 0))
