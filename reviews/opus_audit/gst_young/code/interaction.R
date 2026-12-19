# research/reviews/opus_audit/gst_young/code/interaction.R
# Direct test of "the genotype effect differs between young and adult" on fixed regions.
# All 30 GST libraries. Groups (run x age): a250724, a250917, a260404, P13 (260226), P12 (260404).
# Model ~ 0 + grp + grp:geno (each group has its own baseline and genotype effect), edgeR QL, shared dispersion.
# Contrasts (mutant minus control log2 effects):
#   young_mean        : (P13 + P12)/2                                  -> any genotype effect in young?
#   adult_mean        : (a250724 + a250917 + a260404)/3
#   adult_minus_young : adult_mean - young_mean                        -> interaction
#   a250917_minus_P13 : 5 v 5 against 5 v 5
#   a260404_minus_P12 : same sequencing run (260404), adult 1 v 1 against P12 2 v 2
# Usage: Rscript interaction.R <set> ; output results/interaction_<set>.tsv and per-site tables in scratch.
source("/data2/codex/research/reviews/opus_audit/gst_young/code/de_lib.R")
args <- commandArgs(trailingOnly = TRUE)
set <- args[1]
lib <- load_lib()
lib[, g := fifelse(stage == "adult", paste0("a", batch), stage)]
lib[, g := factor(g, levels = c("a250724", "a250917", "a260404", "P13", "P12"))]
lib[, geno := factor(genotype, levels = c("ctrl", "mut"))]
X <- load_counts(set)[, lib$track]
des <- model.matrix(~0 + g + g:geno, data = lib)
colnames(des) <- make.names(colnames(des))
print(colnames(des))
cn <- colnames(des)
v <- function(w) { x <- setNames(rep(0, length(cn)), cn); x[names(w)] <- w; x }
ge <- function(lv) sprintf("g%s.genomut", lv)
C <- list(
  young_mean = v(setNames(c(.5, .5), ge(c("P13", "P12")))),
  adult_mean = v(setNames(rep(1/3, 3), ge(c("a250724", "a250917", "a260404")))),
  adult_minus_young = v(setNames(c(rep(1/3, 3), -.5, -.5), ge(c("a250724", "a250917", "a260404", "P13", "P12")))),
  a250917_minus_P13 = v(setNames(c(1, -1), ge(c("a250917", "P13")))),
  a260404_minus_P12 = v(setNames(c(1, -1), ge(c("a260404", "P12")))),
  P13 = v(setNames(1, ge("P13"))), P12 = v(setNames(1, ge("P12")))
)
stopifnot(all(sapply(C, function(x) all(names(x) == cn))))
rows <- list()
for (nm in c("lib", "TMM")) {
  e <- edger_ql(X, lib$diffbind_libsize, des, contrasts = C, norm = nm)
  for (k in names(e$tables)) {
    tt <- e$tables[[k]]
    fwrite(tt, file.path(SCR, sprintf("interaction_%s_%s_%s.tsv.gz", set, nm, k)), sep = "\t")
    kk <- ncalls(tt$FDR, tt$logFC)
    rows[[length(rows) + 1]] <- data.table(set = set, norm = nm, contrast = k, n_tested = e$n_tested,
      n_fdr05 = kk["n"], pos = kk["up"], neg = kk["down"], min_fdr = min(tt$FDR), common_disp = e$common_disp,
      prior_df = e$prior_df)
    cat(set, nm, k, kk, "\n")
  }
}
out <- rbindlist(rows)
fwrite(out, file.path(RES, sprintf("interaction_%s.tsv", set)), sep = "\t")
print(out)
