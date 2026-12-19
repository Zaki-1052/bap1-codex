# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_or.R
# Verifier: exact conditional (fisher.test) odds ratios and 95% intervals for the RING1B and
# ATAC contrasts, from the verifier's own counts (v_ring1b_keys.tsv, v_atac.tsv).
# Also Mantel-Haenszel (exact) over within-run RING1B pairs.
# Run: conda run --prefix /data2/codex/work/environments/mariner_env Rscript v_or.R
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
setwd(here)
ft <- function(a, b, c, d) { f <- fisher.test(matrix(c(a, b, c, d), 2, byrow = TRUE)); c(or = unname(f$estimate), lo = f$conf.int[1], hi = f$conf.int[2], p = f$p.value) }
out <- list()
add <- function(test, key, flank, a, b, c, d) {
  r <- ft(a, b, c, d)
  out[[length(out) + 1]] <<- data.frame(test = test, key = key, flank = flank, x_core = a, x_flank = b,
    ref_core = c, ref_flank = d, sample_or = (a / b) / (c / d), cond_or = r[["or"]], lo = r[["lo"]], hi = r[["hi"]], p = r[["p"]])
}
k <- read.delim("v_ring1b_keys.tsv")
rownames(k) <- k$library
g <- function(lib, key, fl) {
  core <- sum(k[lib, paste0(key, "_core")])
  fla <- if (fl == "A") sum(k[lib, paste0(key, c("_Ld", "_pr", "_R"))]) else sum(k[lib, paste0(key, c("_Ld", "_R"))])
  c(core, fla)
}
C4 <- c("RING1B_260810_i1_ctrl", "RING1B_260810_i3_ctrl", "RING1B_260810_i5_ctrl", "RING1B_260430_i9_ctrl")
C3 <- C4[1:3]
pairs <- list(p1 = c("RING1B_260810_i2_mut", "RING1B_260810_i1_ctrl"), p2 = c("RING1B_260810_i4_mut", "RING1B_260810_i3_ctrl"),
              p3 = c("RING1B_260810_i6_mut", "RING1B_260810_i5_ctrl"), p4 = c("RING1B_260430_i10_mut", "RING1B_260430_i9_ctrl"))
for (key in c("ns", "st", "raw")) for (fl in c("A", "B")) {
  for (p in names(pairs)) { m <- g(pairs[[p]][1], key, fl); cc <- g(pairs[[p]][2], key, fl); add(paste("RING1B pair", p), key, fl, m[1], m[2], cc[1], cc[2]) }
  m <- g(c("RING1B_260810_i2_mut", "RING1B_260810_i4_mut"), key, fl)
  add("RING1B i2+i4 vs 4 ctrl", key, fl, m[1], m[2], g(C4, key, fl)[1], g(C4, key, fl)[2])
  add("RING1B i2+i4 vs 3 ctrl (260810 only)", key, fl, m[1], m[2], g(C3, key, fl)[1], g(C3, key, fl)[2])
  d <- g(c("RING1B_260810_i6_mut", "RING1B_260430_i10_mut"), key, fl)
  add("RING1B i2+i4 vs i6+i10 (direct)", key, fl, m[1], m[2], d[1], d[2])
  d6 <- g("RING1B_260810_i6_mut", key, fl)
  add("RING1B i2+i4 vs i6 (direct, 260810 only)", key, fl, m[1], m[2], d6[1], d6[2])
  all3 <- g(c("RING1B_260810_i2_mut", "RING1B_260810_i4_mut", "RING1B_260810_i6_mut"), key, fl)
  add("RING1B 260810 mut i2+i4+i6 vs 3 ctrl", key, fl, all3[1], all3[2], g(C3, key, fl)[1], g(C3, key, fl)[2])
  # exact MH over p1,p2
  arr <- array(0, c(2, 2, 2))
  for (j in 1:2) { m1 <- g(pairs[[j]][1], key, fl); c1 <- g(pairs[[j]][2], key, fl); arr[, , j] <- matrix(c(m1[1], m1[2], c1[1], c1[2]), 2, byrow = TRUE) }
  mh <- mantelhaen.test(arr, exact = TRUE)
  out[[length(out) + 1]] <- data.frame(test = "RING1B MH exact p1+p2", key = key, flank = fl, x_core = NA, x_flank = NA, ref_core = NA,
    ref_flank = NA, sample_or = NA, cond_or = unname(mh$estimate), lo = mh$conf.int[1], hi = mh$conf.int[2], p = mh$p.value)
}
a <- read.delim("v_atac.tsv")
rownames(a) <- a$library
ga <- function(lib, fl) {
  core <- sum(a[lib, "col_core"])
  fla <- if (fl == "A") sum(a[lib, c("col_Ld", "col_pr", "col_R")]) else sum(a[lib, c("col_Ld", "col_R")])
  c(core, fla)
}
ctr <- paste0("ATAC_ctrl", 1:6); mts <- paste0("ATAC_mut", 1:6)
for (fl in c("A", "B")) {
  m1 <- ga("ATAC_mut1", fl)
  add("ATAC_mut1 vs ctrl1-6", "st", fl, m1[1], m1[2], ga(ctr, fl)[1], ga(ctr, fl)[2])
  add("ATAC_mut1 vs ctrl1-5", "st", fl, m1[1], m1[2], ga(ctr[1:5], fl)[1], ga(ctr[1:5], fl)[2])
  add("ATAC_mut1 vs mut2-6", "st", fl, m1[1], m1[2], ga(mts[2:6], fl)[1], ga(mts[2:6], fl)[2])
  o <- ga(mts[2:6], fl)
  add("ATAC mut2-6 vs ctrl1-6", "st", fl, o[1], o[2], ga(ctr, fl)[1], ga(ctr, fl)[2])
  add("ATAC mut2-6 vs ctrl1-5", "st", fl, o[1], o[2], ga(ctr[1:5], fl)[1], ga(ctr[1:5], fl)[2])
  c6 <- ga("ATAC_ctrl6", fl)
  add("ATAC_ctrl6 vs ctrl1-5", "st", fl, c6[1], c6[2], ga(ctr[1:5], fl)[1], ga(ctr[1:5], fl)[2])
}
res <- do.call(rbind, out)
write.table(format(res, digits = 4), "v_or.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(format(res, digits = 3), row.names = FALSE)
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
