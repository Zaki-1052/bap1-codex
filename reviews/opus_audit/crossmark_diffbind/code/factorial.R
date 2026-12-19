# research/reviews/opus_audit/crossmark_diffbind/code/factorial.R
# Re-test the lab's cross-mark DiffBind panels (BAP1 manuscript 4C/S7B, 4H/S7D, S6G, S6I) and two
# same-mark positive controls from realigned fragment counts, crossing normalization x design.
#
# Arms
#   D_full_g    DESeq2, size factors = full library (MAPQ>=15 autosomal fragments) / mean,
#               fitType local, Wald test, ~genotype.            (DiffBind 3 default emulation)
#   D_full_dg   same, ~date + genotype
#   E_full_g    edgeR QL, lib.size = full library, norm.factors = 1, ~genotype
#   E_full_dg   same, ~date + genotype
#   E_tmm_g     edgeR QL, TMM on the in-peak counts (lib.size = reads in tested peaks), ~genotype
#   E_tmm_dg    same, ~date + genotype
#   E_bg_dg     edgeR QL, TMM factors from genome-wide 15 kb bins (DiffBind "background"), ~date + genotype
#   E_anchor_dg edgeR QL, lib.size = reads of the same mark in its own control peak set
#               (H3K27me3 -> 220310 index29 H3K27me3 peaks; H3K27ac -> index25 H3K27ac peaks),
#               ~date + genotype. Mimics a peak-anchored (percentile-like) scale. Not for ATAC.
# Universe: autosomal rows retained in the lab's table (blacklist and filter already applied).
# Usage: Rscript factorial.R <unit_dir> <q15|q0>
# Output: results/factorial_summary_<variant>.tsv, results/calibration_<variant>.tsv,
#         results/per_peak_<analysis>_<variant>.tsv.gz. The background arm always uses MAPQ>=15 bin counts.
suppressMessages({library(DESeq2); library(edgeR); library(data.table)})
set.seed(1)
args <- commandArgs(trailingOnly = TRUE)
here <- if (length(args) >= 1) args[1] else "/data2/codex/research/reviews/opus_audit/crossmark_diffbind"
variant <- if (length(args) >= 2) args[2] else "q15"   # q15: MAPQ >= 15 fragments; q0: all fragments (DiffBind summarizeOverlaps applies no MAPQ filter)
stopifnot(variant %in% c("q15", "q0"))
scratch <- "/data2/codex/work/scratch/opus_audit/crossmark_diffbind"
dpa <- "/data2/rs_256/workdir/DPA"
res_dir <- file.path(here, "results")

lib <- fread(file.path(res_dir, "library_sizes.tsv"))
cfile <- function(ps) if (variant == "q15") file.path(res_dir, paste0("counts_", ps, ".tsv.gz")) else file.path(scratch, paste0("counts_", ps, "_mapq0.tsv.gz"))
cnt <- list(inK27ac = fread(cfile("inK27ac")), inK27me3 = fread(cfile("inK27me3")))
full_col <- if (variant == "q15") "frag_autosomal_q15" else "frag_autosomal_all"
bins <- fread(file.path(scratch, "bins_15kb.tsv.gz"))

analyses <- data.table(
  analysis = c("K27me3_inK27ac", "K27ac_inK27me3", "ATAC_inK27ac", "ATAC_inK27me3", "K27ac_inK27ac", "K27me3_inK27me3"),
  claim    = c("4C/S7B", "4H/S7D", "S6G", "S6I", "control (2A/2B-like)", "control (3A-like)"),
  mark     = c("H3K27me3", "H3K27ac", "ATAC", "ATAC", "H3K27ac", "H3K27me3"),
  peakset  = c("inK27ac", "inK27me3", "inK27ac", "inK27me3", "inK27ac", "inK27me3"),
  table    = c("in_K27ac/K27me3_inK27ac_Bap1_adult/K27me3_inK27ac_Bap1_adult_diffbind_results.txt",
               "in_K27me3/K27ac_inK27me3_Bap1_adult/K27ac_inK27me3_Bap1_adult_diffbind_results.txt",
               "in_K27ac/ATAC_inK27ac_Bap1/ATAC_inK27ac_Bap1_diffbind_results.txt",
               "in_K27me3/ATAC_inK27me3_Bap1/ATAC_inK27me3_Bap1_diffbind_results.txt",
               "in_K27ac/K27ac_inK27ac_Bap1_adult/K27ac_inK27ac_Bap1_adult_diffbind_results.txt",
               "in_K27me3/K27me3_inK27me3_Bap1_adult/K27me3_inK27me3_Bap1_adult_diffbind_results.txt"))
own_peakset <- c(H3K27me3 = "inK27me3", H3K27ac = "inK27ac")
autos <- paste0("chr", 1:19)

fit_deseq <- function(y, sf, cd, form) {
  dds <- DESeqDataSetFromMatrix(y, cd, form)
  sizeFactors(dds) <- sf
  dds <- estimateDispersions(dds, fitType = "local", quiet = TRUE)
  dds <- nbinomWaldTest(dds, quiet = TRUE)
  r <- results(dds, contrast = c("genotype", "mut", "ctrl"))
  p <- r$padj; p[is.na(p)] <- 1
  data.table(logFC = r$log2FoldChange, pval = r$pvalue, FDR = p)
}
fit_edger <- function(y, lib.size, nf, cd, form) {
  d <- DGEList(y, lib.size = lib.size, norm.factors = nf)
  X <- model.matrix(form, cd)
  d <- estimateDisp(d, X)
  f <- glmQLFit(d, X, robust = TRUE)
  t <- glmQLFTest(f, coef = "genotypemut")
  tt <- topTags(t, n = Inf, sort.by = "none")$table
  data.table(logFC = tt$logFC, pval = tt$PValue, FDR = tt$FDR)
}

summ <- list(); calib <- list()
for (a in seq_len(nrow(analyses))) {
  A <- analyses[a]
  lab <- fread(file.path(dpa, A$table))
  lab[, peak_id := paste0(seqnames, ":", start, "-", end)]
  lab_auto <- lab[seqnames %in% autos]
  lab_auto[, dConc := Conc_mut - Conc_ctrl]
  L <- lib[mark == A$mark][order(genotype, date, sample)]
  cd <- data.frame(genotype = factor(L$genotype, levels = c("ctrl", "mut")),
                   date = factor(L$date), row.names = L$sample)
  C <- cnt[[A$peakset]]
  C <- C[match(lab_auto$peak_id, C$peak_id)]
  if (anyNA(C$peak_id)) stop("lab peaks missing from recount: ", A$analysis)
  y <- as.matrix(C[, L$sample, with = FALSE]); rownames(y) <- C$peak_id
  full <- as.numeric(L[[full_col]])
  sf_full <- full / mean(full)
  # background: TMM on 15 kb bins with >= 20 fragments summed over the mark's libraries
  B <- as.matrix(bins[, L$sample, with = FALSE]); B <- B[rowSums(B) >= 20, ]
  nf_bg <- calcNormFactors(DGEList(B, lib.size = colSums(B)), method = "TMM")$samples$norm.factors
  arms <- list(
    D_full_g  = fit_deseq(y, sf_full, cd, ~genotype),
    D_full_dg = fit_deseq(y, sf_full, cd, ~date + genotype),
    E_full_g  = fit_edger(y, full, rep(1, ncol(y)), cd, ~genotype),
    E_full_dg = fit_edger(y, full, rep(1, ncol(y)), cd, ~date + genotype))
  dt <- calcNormFactors(DGEList(y), method = "TMM")
  arms$E_tmm_g  <- fit_edger(y, dt$samples$lib.size, dt$samples$norm.factors, cd, ~genotype)
  arms$E_tmm_dg <- fit_edger(y, dt$samples$lib.size, dt$samples$norm.factors, cd, ~date + genotype)
  arms$E_bg_dg  <- fit_edger(y, colSums(B), nf_bg, cd, ~date + genotype)
  if (A$mark %in% names(own_peakset)) {
    anc <- colSums(as.matrix(cnt[[own_peakset[[A$mark]]]][, L$sample, with = FALSE]))  # all autosomal own-mark peaks
    arms$E_anchor_dg <- fit_edger(y, anc, rep(1, ncol(y)), cd, ~date + genotype)
  }
  # implied genotype offset of each normalization relative to the full-library scale (log2, mut - ctrl)
  offs <- list(full = 0,
               tmm = mean(log2(dt$samples$lib.size * dt$samples$norm.factors / full)[cd$genotype == "mut"]) -
                     mean(log2(dt$samples$lib.size * dt$samples$norm.factors / full)[cd$genotype == "ctrl"]),
               bg = mean(log2(colSums(B) * nf_bg / full)[cd$genotype == "mut"]) - mean(log2(colSums(B) * nf_bg / full)[cd$genotype == "ctrl"]))
  if (A$mark %in% names(own_peakset)) offs$anchor <- mean(log2(anc / full)[cd$genotype == "mut"]) - mean(log2(anc / full)[cd$genotype == "ctrl"])
  lab_sig <- lab_auto$FDR < 0.05
  lab_up <- lab_sig & lab_auto$Fold > 0; lab_dn <- lab_sig & lab_auto$Fold < 0
  per_peak <- data.table(peak_id = lab_auto$peak_id, lab_Fold = lab_auto$Fold, lab_dConc = lab_auto$dConc, lab_FDR = lab_auto$FDR)
  for (nm in names(arms)) {
    r <- arms[[nm]]
    up <- r$FDR < 0.05 & r$logFC > 0; dn <- r$FDR < 0.05 & r$logFC < 0
    off <- switch(sub("^[DE]_([a-z]+)_.*$", "\\1", nm), full = offs$full, tmm = offs$tmm, bg = offs$bg, anchor = offs$anchor)
    summ[[length(summ) + 1]] <- data.table(
      variant = variant, analysis = A$analysis, claim = A$claim, arm = nm, n_tested = nrow(y),
      up = sum(up), down = sum(dn), up_over_down = round(sum(up) / max(sum(dn), 1), 2),
      median_logFC = round(median(r$logFC), 3), frac_logFC_pos = round(mean(r$logFC > 0), 3),
      norm_offset_vs_full = round(off, 3),
      lab_up = sum(lab_up), lab_down = sum(lab_dn),
      lab_up_recovered = sum(lab_up & up), lab_down_recovered = sum(lab_dn & dn),
      lab_sig_sign_flipped = sum(lab_sig & sign(r$logFC) != sign(lab_auto$Fold)),
      spearman_vs_lab_dConc = round(cor(r$logFC, lab_auto$dConc, method = "spearman"), 3))
    per_peak[, (paste0(nm, "_logFC")) := round(r$logFC, 4)]
    per_peak[, (paste0(nm, "_FDR")) := signif(r$FDR, 4)]
  }
  fwrite(per_peak, file.path(res_dir, paste0("per_peak_", A$analysis, "_", variant, ".tsv.gz")), sep = "\t")
  # Calibration of counts and library size against the lab's Conc columns (group means of
  # full-library-normalized counts): compare log2 group-mean normalized counts.
  for (ls_name in c("frag_autosomal_q15", "frag_autosomal_all", "proper", "all_pairs")) {
    ls <- as.numeric(L[[ls_name]]); nc <- sweep(y, 2, ls / mean(ls), "/")
    mc <- log2(rowMeans(nc[, cd$genotype == "ctrl", drop = FALSE]) + 1)  # +1 guards zeros only
    mm <- log2(rowMeans(nc[, cd$genotype == "mut", drop = FALSE]) + 1)
    ok <- rowSums(y) >= 20
    calib[[length(calib) + 1]] <- data.table(
      variant = variant, analysis = A$analysis, libsize = ls_name, n_peaks_ge20 = sum(ok),
      median_my_minus_lab_dConc = round(median((mm - mc)[ok] - lab_auto$dConc[ok]), 4),
      pearson_dConc = round(cor((mm - mc)[ok], lab_auto$dConc[ok]), 4),
      pearson_Conc_ctrl = round(cor(mc[ok], lab_auto$Conc_ctrl[ok]), 4),
      median_ConcCtrl_offset = round(median(mc[ok] - lab_auto$Conc_ctrl[ok]), 3),
      lab_median_dConc = round(median(lab_auto$dConc[ok]), 4),
      my_median_dConc = round(median((mm - mc)[ok]), 4))
  }
  message(sprintf("%s done", A$analysis))
}
S <- rbindlist(summ); fwrite(S, file.path(res_dir, paste0("factorial_summary_", variant, ".tsv")), sep = "\t")
K <- rbindlist(calib); fwrite(K, file.path(res_dir, paste0("calibration_", variant, ".tsv")), sep = "\t")
print(S[, .(analysis, arm, n_tested, up, down, up_over_down, median_logFC, frac_logFC_pos, norm_offset_vs_full, lab_up, lab_down, lab_up_recovered, lab_down_recovered, lab_sig_sign_flipped, spearman_vs_lab_dConc)], nrows = 200)
print(K, nrows = 200)
cat("versions: DESeq2", as.character(packageVersion("DESeq2")), "edgeR", as.character(packageVersion("edgeR")), "R", R.version.string, "\n")
