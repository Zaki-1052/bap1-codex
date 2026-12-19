#!/usr/bin/env Rscript
# research/reviews/opus_audit/meth_result4/code/models.R
# Pool-level genotype tests for every feature of the six run-5 annotation contexts,
# plus sex and null-contrast calibration tests.
#
# Inputs: results/counts_<context>.tsv.gz from counts.py (exact per-pool sums).
# Models (8 pools, one per genotype x sex x batch cell; design mirrors the lab's
#   `--covariates sex batch`):
#   edgeR quasi-likelihood on paired success/other counts (Chen et al. 2017 design;
#     same construction as Astra's investigations/counts/inference.R), coefficient = genotype.
#   limma on arcsine-sqrt pool fractions and on percentage points, robust eBayes with a
#     trend in log10(number of CpGs).
# Families: BH within context x mark x chromosome class (autosomes; chrX separately).
# Sex calibration (limma asin): design [1, G, B, S, X] for X in each two- or three-way
#   interaction contrast (GxS, GxB, BxS, GxBxS) coded +-1. Under exchangeable noise S and X
#   coefficients have identical null distributions, so the number of S calls is compared with
#   the number of X calls from the same fit.
suppressPackageStartupMessages({library(edgeR); library(limma)})
here <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value=TRUE))), ".."))
res <- file.path(here, "results")
meta <- read.delim("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/metadata.tsv", stringsAsFactors=FALSE)
ids <- c('evoC-Bap1-ctrl-F','evoC-Bap1-ctrl-F-B2','evoC-Bap1-ctrl-M','evoC-Bap1-ctrl-M-B2',
         'evoC-Bap1-mut-F','evoC-Bap1-mut-F-B2','evoC-Bap1-mut-M','evoC-Bap1-mut-M-B2')
md <- meta[match(ids, meta$sample_id), ]
stopifnot(all(md$sample_id == ids))
G <- ifelse(md$condition == "mutant", 1, -1)
S <- ifelse(md$sex == "male", 1, -1)
B <- ifelse(md$batch == 2, 1, -1)
contrasts <- list(G=G, S=S, B=B, GxS=G*S, GxB=G*B, BxS=B*S, GxBxS=G*B*S)
cm <- do.call(cbind, contrasts)
stopifnot(abs(crossprod(cm) - diag(8, 7)) < 1e-12)   # orthogonal, balanced 2^3 design
print(cbind(md[, c("sample_id","condition","sex","batch")], cm))

# Genotype design: intercept, male, batch, genotype (0/1) -- coefficient on the 0/1 scale.
md$gt <- as.integer(md$condition == "mutant"); md$male <- as.integer(md$sex == "male")
xg <- model.matrix(~ male + factor(batch) + gt, md)
stopifnot(colnames(xg)[ncol(xg)] == "gt", qr(xg)$rank == 4)

limma_fit <- function(frac, design, sites, transform, coef) {
  v <- if (transform == "asin") asin(sqrt(frac)) else frac * 100
  out <- data.frame(beta=rep(NA_real_, nrow(v)), s2post=NA_real_, df=NA_real_, p=1)
  good <- is.finite(rowSums(v)) & rowSums(abs(v - rowMeans(v))) > 1e-12
  model <- lmFit(v[good, , drop=FALSE], design)
  active <- is.finite(model$sigma) & model$sigma > 1e-10
  if (any(!active)) { good[which(good)[!active]] <- FALSE; model <- lmFit(v[good, , drop=FALSE], design) }
  model <- eBayes(model, trend=log10(sites[good]), robust=TRUE)
  out$beta[good] <- model$coefficients[, coef]
  out$s2post[good] <- model$s2.post
  out$df[good] <- model$df.total
  out$p[good] <- model$p.value[, coef]
  out
}

edge_fit <- function(a, den, design) {
  model <- modelMatrixMeth(design)
  stopifnot(qr(model)$rank == ncol(model), all(model[seq(1,16,2), ncol(model)] == md$gt),
            all(model[seq(2,16,2), ncol(model)] == 0))
  out <- data.frame(beta=rep(NA_real_, nrow(a)), p=1)
  keep <- rowSums(a) > 0 & rowSums(den - a) > 0
  k <- matrix(NA_real_, sum(keep), 16)
  k[, seq(1,16,2)] <- a[keep, , drop=FALSE]
  k[, seq(2,16,2)] <- (den - a)[keep, , drop=FALSE]
  fit <- glmQLFit(k, design=model, lib.size=rep(1e6, 16), robust=TRUE, legacy=FALSE)
  test <- glmQLFTest(fit, coef=ncol(model))
  out$beta[keep] <- test$table$logFC
  out$p[keep] <- test$table$PValue
  out
}

all_rows <- list(); calib <- list()
for (ctx in c("genes","promoters","tss","cgi","shores","shelves")) {
  d <- read.delim(file.path(res, paste0("counts_", ctx, ".tsv.gz")), check.names=FALSE,
                  stringsAsFactors=FALSE, colClasses=c(Chromosome="character"))
  for (cls in c("auto", "X")) {
    sel <- if (cls == "auto") d$Chromosome %in% as.character(1:19) else d$Chromosome == "X"
    e <- d[sel, ]
    getm <- function(f) as.matrix(e[, paste0(ids, "|", f)])
    n <- getm("n"); keep <- rowSums(n == 0) == 0   # every pool must have >=1 call to form fractions
    cat(ctx, cls, "features", nrow(e), "with all pools covered", sum(keep), "\n")
    e <- e[keep, ]; n <- n[keep, , drop=FALSE]
    for (mk in c("mc","hmc","modc")) {
      a <- getm(mk)[keep, , drop=FALSE]
      frac <- a / n
      delta <- 100 * (rowMeans(frac[, md$gt == 1]) - rowMeans(frac[, md$gt == 0]))
      base <- data.frame(context=ctx, chrom_class=cls, row=e$row, mark=mk, delta_pp=delta,
                         ctrl_pct=100*rowMeans(frac[, md$gt == 0]), sites=e$new_sites, N=rowSums(n))
      for (method in c("edgeR","asin","percent")) {
        r <- if (method == "edgeR") edge_fit(a, n, xg) else limma_fit(frac, xg, e$new_sites, method, ncol(xg))
        if (method == "percent") { ok <- is.finite(r$beta); stopifnot(max(abs(r$beta[ok] - delta[ok])) < 1e-7) }
        q <- p.adjust(r$p, "BH")
        all_rows[[length(all_rows) + 1]] <- cbind(base, method=method, beta=r$beta, p=r$p, q=q,
                                                 s2post=if (is.null(r$s2post)) NA_real_ else r$s2post,
                                                 df=if (is.null(r$df)) NA_real_ else r$df)
        cat(ctx, cls, mk, method, "up", sum(q < .05 & r$beta > 0, na.rm=TRUE), "down",
            sum(q < .05 & r$beta < 0, na.rm=TRUE), "of", nrow(e), "\n")
      }
      # Sex calibration: same design for S and an interaction contrast X.
      if (mk != "modc") for (xn in c("GxS","GxB","BxS","GxBxS")) {
        dd <- cbind(1, G=G, B=B, S=S, X=contrasts[[xn]])
        for (coef in c("S","X")) {
          r <- limma_fit(frac, dd, e$new_sites, "asin", coef)
          q <- p.adjust(r$p, "BH")
          calib[[length(calib) + 1]] <- data.frame(context=ctx, chrom_class=cls, mark=mk, other=xn,
            tested=ifelse(coef == "S", "S", xn), n=nrow(e), calls=sum(q < .05), p_lt_001=sum(r$p < .001))
        }
      }
    }
  }
}
full <- do.call(rbind, all_rows)
f <- gzfile(file.path(res, "pool_models.tsv.gz"), "wt"); write.table(full, f, sep="\t", row.names=FALSE, quote=FALSE); close(f)
cal <- do.call(rbind, calib)
write.table(cal, file.path(res, "sex_calibration.tsv"), sep="\t", row.names=FALSE, quote=FALSE)
print(cal)
print(sessionInfo())
