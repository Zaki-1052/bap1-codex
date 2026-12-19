# research/reviews/opus_audit/gst_young/code/de_runs.R
# Genotype tests for every GST design on fixed region sets with identical settings.
# Methods: DiffBind-equivalent DESeq2 (full library size) and edgeR QL with full library size or TMM.
# Output: results/calls.tsv (one row per design x region set x method), per-site tables in scratch.
source("/data2/codex/research/reviews/opus_audit/gst_young/code/de_lib.R")
args <- commandArgs(trailingOnly = TRUE)
only_set <- if (length(args)) args[1] else NA
lib <- load_lib()
sel <- function(expr) lib[eval(expr)]
designs <- list(
  adult14       = list(l = quote(stage == "adult" & batch %in% c("250724", "250917")), run = FALSE),
  adult14_run   = list(l = quote(stage == "adult" & batch %in% c("250724", "250917")), run = TRUE),
  adult16_run   = list(l = quote(stage == "adult"), run = TRUE),
  a250917_5v5   = list(l = quote(stage == "adult" & batch == "250917"), run = FALSE),
  a250724_2v2   = list(l = quote(stage == "adult" & batch == "250724"), run = FALSE),
  P13_5v5       = list(l = quote(stage == "P13"), run = FALSE),
  P12_2v2       = list(l = quote(stage == "P12"), run = FALSE),
  young7v7_run  = list(l = quote(stage %in% c("P12", "P13")), run = TRUE)
)
sets <- c("adult", "p13", "p12", "union")
if (!is.na(only_set)) sets <- only_set
rows <- list()
for (s in sets) {
  X0 <- load_counts(s)
  for (dn in names(designs)) {
    d <- designs[[dn]]
    L <- sel(d$l)
    X <- X0[, L$track]
    t0 <- Sys.time()
    r <- deseq_lab(X, L$diffbind_libsize, L$genotype, if (d$run) L$batch else NULL)
    fwrite(r, file.path(SCR, sprintf("deseq_%s_%s.tsv.gz", s, dn)), sep = "\t")
    k <- ncalls(r$padj, r$lfc)
    rows[[length(rows) + 1]] <- data.table(set = s, design = dn, method = "DESeq2_lib(DiffBind)", n_ctrl = sum(L$genotype == "ctrl"),
      n_mut = sum(L$genotype == "mut"), n_regions = nrow(r), n_calls = k["n"], up = k["up"], down = k["down"],
      min_fdr = min(r$padj), common_disp = NA_real_, secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
    cat(s, dn, "DESeq2", k, "\n")
    geno <- factor(L$genotype, levels = c("ctrl", "mut"))
    des <- if (d$run) model.matrix(~factor(L$batch) + geno) else model.matrix(~geno)
    for (nm in c("lib", "TMM")) {
      e <- edger_ql(X, L$diffbind_libsize, des, coefs = list(geno = ncol(des)), norm = nm)
      tt <- e$tables$geno
      fwrite(tt, file.path(SCR, sprintf("edger_%s_%s_%s.tsv.gz", nm, s, dn)), sep = "\t")
      k <- ncalls(tt$FDR, tt$logFC)
      rows[[length(rows) + 1]] <- data.table(set = s, design = dn, method = paste0("edgeR_QL_", nm), n_ctrl = sum(L$genotype == "ctrl"),
        n_mut = sum(L$genotype == "mut"), n_regions = e$n_tested, n_calls = k["n"], up = k["up"], down = k["down"],
        min_fdr = min(tt$FDR), common_disp = e$common_disp, secs = NA_real_)
      cat(s, dn, nm, k, "disp", e$common_disp, "\n")
    }
  }
}
out <- rbindlist(rows)
fn <- if (is.na(only_set)) "calls.tsv" else sprintf("calls_%s.tsv", only_set)
fwrite(out, file.path(RES, fn), sep = "\t")
print(out)
sessionInfo()
