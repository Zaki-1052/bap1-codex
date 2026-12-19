# research/reviews/opus_audit/gst_young/code/power.R
# How many calls would the lab pipeline make in ADULTS at the young designs' sample sizes?
# DiffBind-equivalent DESeq2 (full library size) on fixed region sets; random genotype-balanced subsets.
#   5v5 from the 7v7 (250724 + 250917): N5 random subsets (seeded) out of 441
#   2v2 within run 250917: all 100
#   2v2 from the 7v7 (mixed runs): N2 random subsets out of 441
# Region set given as argument: "adult" (lab adult full peaks) or "p13" (young 401 bp geometry, 91,074 windows).
# Usage: Rscript power.R <set> <N5> <N2> <seed>
source("/data2/codex/research/reviews/opus_audit/gst_young/code/de_lib.R")
args <- commandArgs(trailingOnly = TRUE)
set <- args[1]; N5 <- as.integer(args[2]); N2 <- as.integer(args[3]); seed <- as.integer(args[4])
lib <- load_lib()
X0 <- load_counts(set)
A <- lib[stage == "adult" & batch %in% c("250724", "250917")]
ac <- A[genotype == "ctrl", track]; am <- A[genotype == "mut", track]
bc <- A[genotype == "ctrl" & batch == "250917", track]; bm <- A[genotype == "mut" & batch == "250917", track]
set.seed(seed)
pick <- function(cs, ms, k, n) {
  allc <- combn(cs, k, simplify = FALSE); allm <- combn(ms, k, simplify = FALSE)
  grid <- expand.grid(i = seq_along(allc), j = seq_along(allm))
  if (!is.na(n) && n < nrow(grid)) grid <- grid[sample(nrow(grid), n), ]
  lapply(seq_len(nrow(grid)), function(r) c(allc[[grid$i[r]]], allm[[grid$j[r]]]))
}
jobs <- c(
  setNames(pick(ac, am, 5, N5), paste0("s5v5_7v7_", seq_len(min(N5, 441)))),
  setNames(pick(bc, bm, 2, NA), paste0("s2v2_250917_", 1:100)),
  setNames(pick(ac, am, 2, N2), paste0("s2v2_7v7_", seq_len(min(N2, 441))))
)
rows <- list()
for (jn in names(jobs)) {
  tr <- jobs[[jn]]
  L <- lib[match(tr, track)]
  r <- deseq_lab(X0[, tr], L$diffbind_libsize, L$genotype)
  k <- ncalls(r$padj, r$lfc)
  rows[[jn]] <- data.table(set = set, subset = jn, design = sub("_[0-9]+$", "", jn), libs = paste(tr, collapse = ","),
                           n_regions = nrow(r), n_calls = k["n"], up = k["up"], down = k["down"], min_fdr = min(r$padj))
  cat(jn, k, "\n")
}
out <- rbindlist(rows)
fwrite(out, file.path(RES, sprintf("power_%s.tsv", set)), sep = "\t")
print(out[, .(n = .N, median = median(n_calls), q10 = quantile(n_calls, .1), q90 = quantile(n_calls, .9),
              min = min(n_calls), max = max(n_calls), frac_zero = mean(n_calls == 0)), by = design])
