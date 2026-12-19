# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_ring1b_extra.R
# i6(+i10) against controls, flank B and A, ns and st keys (verifier counts, v_ring1b_keys.tsv).
setwd(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))))
k <- read.delim("v_ring1b_keys.tsv"); rownames(k) <- k$library
g <- function(l, key, f) c(sum(k[l, paste0(key, "_core")]), sum(as.matrix(k[l, paste0(key, if (f == "A") c("_Ld", "_pr", "_R") else c("_Ld", "_R"))])))
C4 <- c("RING1B_260810_i1_ctrl", "RING1B_260810_i3_ctrl", "RING1B_260810_i5_ctrl", "RING1B_260430_i9_ctrl"); C3 <- C4[1:3]
for (key in c("ns", "st")) for (f in c("A", "B")) {
  for (s in list(list("i6+i10 vs 4 ctrl", c("RING1B_260810_i6_mut", "RING1B_260430_i10_mut"), C4), list("i6 vs 3 260810 ctrl", "RING1B_260810_i6_mut", C3))) {
    m <- g(s[[2]], key, f); cc <- g(s[[3]], key, f); ft <- fisher.test(matrix(c(m, cc), 2, byrow = TRUE))
    cat(sprintf("%s key=%s flank=%s: %d/%d vs %d/%d OR %.3f (%.3f-%.3f) p %.3g\n", s[[1]], key, f, m[1], m[2], cc[1], cc[2], (m[1]/m[2])/(cc[1]/cc[2]), ft$conf.int[1], ft$conf.int[2], ft$p.value))
  }
}
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
