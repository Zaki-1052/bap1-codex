# research/reviews/opus_audit/gst_young/verify/code/fc_deseq.R
# DESeq2 (DiffBind 3.16 settings: size factors = library size / mean, fitType "local", Wald, results() defaults,
# NA padj -> 1) on the independent featureCounts matrix of the lab's adult regions (autosomal, 36,413).
# Library size = featureCounts MAPQ>=15 fragments on chr1-19 + chrX (own count; not the auditor's or DiffBind's).
# Designs: P13 5 v 5; adult 250917 5 v 5; adult 7 v 7 (~cond and ~run + cond); P12 2 v 2;
# and a direct age x genotype test on P13 + adult 250917 (20 libraries): ~ age + cond + age:cond,
# Wald test of the interaction coefficient (P13 genotype effect minus adult 250917 genotype effect).
# A second interaction implementation uses edgeR QL (lib sizes as above) on the same 20 libraries.
suppressMessages({library(DESeq2); library(edgeR); library(data.table)})
SCR <- "/data2/codex/work/scratch/opus_audit/gst_young_verify"
RES <- "/data2/codex/research/reviews/opus_audit/gst_young/verify/results"
M <- fread(file.path(SCR, "fc_adult_autosomal.tsv.gz"))
L <- fread(file.path(RES, "fc_libraries.tsv"), colClasses = list(character = "run"))
X <- as.matrix(M[, L$lib, with = FALSE]); rownames(X) <- M$Geneid; storage.mode(X) <- "integer"
lab_sig <- M$FDR < 0.05
ds <- function(idx, design, cd) {
  Xi <- X[, idx, drop = FALSE]
  keep <- rowSums(Xi) > 0
  dds <- DESeqDataSetFromMatrix(Xi[keep, ], cd, design)
  ls <- L$tot_autX[idx]
  sizeFactors(dds) <- ls / mean(ls)
  dds <- suppressMessages(estimateDispersions(dds, fitType = "local", quiet = TRUE))
  nbinomWaldTest(dds, quiet = TRUE)
}
res_of <- function(dds, name) {
  r <- results(dds, name = name); p <- r$padj; p[is.na(p)] <- 1
  data.table(Geneid = rownames(r), lfc = r$log2FoldChange, padj = p)
}
summ <- function(r, tag) {
  r <- merge(r, M[, .(Geneid, FDR, Fold)], by = "Geneid")
  s <- r$padj < 0.05; ls <- r$FDR < 0.05
  data.table(test = tag, n_tested = nrow(r), calls = sum(s), pos = sum(s & r$lfc > 0), neg = sum(s & r$lfc < 0),
             min_padj = min(r$padj), shared_with_lab = sum(s & ls), lab_calls = sum(ls))
}
mkcd <- function(idx, run = FALSE, age = FALSE) {
  cd <- data.frame(row.names = L$lib[idx], cond = factor(L$genotype[idx], levels = c("ctrl", "mut")))
  if (run) cd$run <- factor(L$run[idx])
  if (age) cd$age <- factor(ifelse(L$stage[idx] == "adult", "adult", "P13"), levels = c("adult", "P13"))
  cd
}
rows <- list()
add <- function(idx, design, tag, run = FALSE, age = FALSE, coef = "cond_mut_vs_ctrl") {
  dds <- ds(idx, design, mkcd(idx, run, age))
  r <- res_of(dds, coef)
  fwrite(r, file.path(SCR, paste0("fc_deseq_", gsub("[^A-Za-z0-9]+", "_", tag), ".tsv.gz")), sep = "\t")
  s <- summ(r, tag); print(s); rows[[length(rows) + 1]] <<- s
  invisible(r)
}
iP13 <- which(L$stage == "P13")
i917 <- which(L$grp == "a250917")
iA14 <- which(L$grp %in% c("a250917", "a250724"))
iP12 <- which(L$stage == "P12")
add(iP13, ~cond, "P13 5v5 ~cond")
add(i917, ~cond, "adult 250917 5v5 ~cond")
add(iA14, ~cond, "adult 7v7 ~cond (lab design)")
add(iA14, ~run + cond, "adult 7v7 ~run + cond", run = TRUE)
add(iP12, ~cond, "P12 2v2 ~cond")
i20 <- c(i917, iP13)
ri <- add(i20, ~age + cond + age:cond, "interaction P13 minus adult250917 (DESeq2 Wald; pos/neg are P13 minus adult)", age = TRUE, coef = "ageP13.condmut")
# edgeR QL on the same 20 libraries, library-size normalization (no TMM), own library sizes
cd <- mkcd(i20, age = TRUE)
des <- model.matrix(~age + cond + age:cond, data = cd)
y <- DGEList(X[, i20], lib.size = L$tot_autX[i20])
keep <- filterByExpr(y, design = des); y <- y[keep, , keep.lib.sizes = TRUE]
y <- estimateDisp(y, des); fit <- glmQLFit(y, des, robust = TRUE)
tt <- topTags(glmQLFTest(fit, coef = "ageP13:condmut"), n = Inf, sort.by = "none")$table
e <- data.table(Geneid = rownames(tt), lfc = tt$logFC, padj = tt$FDR)
s <- summ(e, "interaction P13 minus adult250917 (20-lib edgeR QL, lib; pos/neg are P13 minus adult)"); print(s); rows[[length(rows) + 1]] <- s
yT <- calcNormFactors(DGEList(X[, i20][keep, ]), method = "TMM")
yT <- estimateDisp(yT, des); fitT <- glmQLFit(yT, des, robust = TRUE)
ttT <- topTags(glmQLFTest(fitT, coef = "ageP13:condmut"), n = Inf, sort.by = "none")$table
eT <- data.table(Geneid = rownames(ttT), lfc = ttT$logFC, padj = ttT$FDR)
s <- summ(eT, "interaction P13 minus adult250917 (20-lib edgeR QL, TMM; pos/neg are P13 minus adult)"); print(s); rows[[length(rows) + 1]] <- s
# 30-library recompute of the auditor's model: edgeR QL ~0 + grp + grp:geno, shared dispersion,
# contrast a250917 genotype effect minus P13 genotype effect (adult minus young; same sign as the auditor).
L[, g := factor(grp, levels = c("a250724", "a250917", "a260404", "P13", "P12"))]
L[, geno := factor(genotype, levels = c("ctrl", "mut"))]
d30 <- model.matrix(~0 + g + g:geno, data = L); colnames(d30) <- make.names(colnames(d30))
con <- setNames(rep(0, ncol(d30)), colnames(d30)); con["ga250917.genomut"] <- 1; con["gP13.genomut"] <- -1
con2 <- setNames(rep(0, ncol(d30)), colnames(d30)); con2["ga260404.genomut"] <- 1; con2["gP12.genomut"] <- -1
for (nm in c("lib", "TMM")) {
  y30 <- if (nm == "lib") DGEList(X, lib.size = L$tot_autX) else calcNormFactors(DGEList(X), method = "TMM")
  k30 <- filterByExpr(y30, design = d30); y30 <- y30[k30, , keep.lib.sizes = TRUE]
  y30 <- estimateDisp(y30, d30); f30 <- glmQLFit(y30, d30, robust = TRUE)
  for (cc in list(list("a250917_minus_P13", con), list("a260404_minus_P12", con2))) {
    t30 <- topTags(glmQLFTest(f30, contrast = cc[[2]]), n = Inf, sort.by = "none")$table
    e30 <- data.table(Geneid = rownames(t30), lfc = t30$logFC, padj = t30$FDR)
    s <- summ(e30, sprintf("30-lib edgeR QL %s (%s), adult minus young", cc[[1]], nm)); print(s); rows[[length(rows) + 1]] <- s
  }
}
# common dispersion, P13 vs adult 250917 (edgeR, lib sizes, each 5 v 5 alone), all regions and lab-up sites only
up <- M$FDR < 0.05 & M$Fold > 0
for (nm in c("P13", "a250917")) {
  ii <- if (nm == "P13") iP13 else i917
  d1 <- model.matrix(~factor(L$genotype[ii]))
  for (sc in c("all", "lab_up")) {
    rr <- if (sc == "all") rep(TRUE, nrow(X)) else up
    yy <- DGEList(X[rr, ii], lib.size = L$tot_autX[ii]); kk <- filterByExpr(yy, design = d1)
    yy <- estimateDisp(yy[kk, , keep.lib.sizes = TRUE], d1)
    cat(nm, sc, "edgeR common dispersion", yy$common.dispersion, "n_rows", nrow(yy), "\n")
  }
}
out <- rbindlist(rows)
fwrite(out, file.path(RES, "fc_deseq_calls.tsv"), sep = "\t")
print(out)
sessionInfo()
