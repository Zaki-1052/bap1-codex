# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_ctrl3.R
# Verifier: H2AK119ubLateCtrl3 and 260812 i18 retention from the verifier's parquet / BAM
# recounts (v_parquet.tsv, v_260812.tsv); exact fisher.test intervals; quasi-binomial
# dispersion among the other adult H2AK119ub controls; uniform-background reference for i18.
# Run: conda run --prefix /data2/codex/work/environments/mariner_env Rscript v_ctrl3.R
args <- commandArgs(trailingOnly = FALSE)
setwd(dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)]))))
p <- read.delim("v_parquet.tsv"); rownames(p) <- p$library
fl <- function(lib, key, f) if (f == "A") rowSums(p[lib, paste0(key, c("_Ld", "_pr", "_R")), drop = FALSE]) else rowSums(p[lib, paste0(key, c("_Ld", "_R")), drop = FALSE])
co <- function(lib, key) p[lib, paste0(key, "_core")]
res <- list()
add <- function(test, key, f, a, b, c, d) { ft <- fisher.test(matrix(c(a, b, c, d), 2, byrow = TRUE))
  res[[length(res) + 1]] <<- data.frame(test, key, flank = f, x_core = a, x_flank = b, ref_core = c, ref_flank = d,
    sample_or = (a / b) / (c / d), lo = ft$conf.int[1], hi = ft$conf.int[2], p = ft$p.value) }
ctl <- paste0("H2AK119ubLateCtrl", 1:6); mut <- paste0("H2AK119ubLateMut", 1:6); oth <- setdiff(ctl, "H2AK119ubLateCtrl3")
for (key in c("raw", "ns")) for (f in c("A", "B")) {
  add("Ctrl3 vs other 5 controls", key, f, co("H2AK119ubLateCtrl3", key), fl("H2AK119ubLateCtrl3", key, f), sum(co(oth, key)), sum(fl(oth, key, f)))
  add("Ctrl3 vs same-date Ctrl4", key, f, co("H2AK119ubLateCtrl3", key), fl("H2AK119ubLateCtrl3", key, f), co("H2AK119ubLateCtrl4", key), fl("H2AK119ubLateCtrl4", key, f))
  add("Ctrl3 vs 6 mutants", key, f, co("H2AK119ubLateCtrl3", key), fl("H2AK119ubLateCtrl3", key, f), sum(co(mut, key)), sum(fl(mut, key, f)))
  add("6 mutants vs 5 controls (Ctrl3 excluded)", key, f, sum(co(mut, key)), sum(fl(mut, key, f)), sum(co(oth, key)), sum(fl(oth, key, f)))
  add("6 mutants vs 6 controls (Ctrl3 included)", key, f, sum(co(mut, key)), sum(fl(mut, key, f)), sum(co(ctl, key)), sum(fl(ctl, key, f)))
}
# quasi-binomial dispersion among the 5 other controls (ns, flank B) and a dispersion-scaled test of Ctrl3
y <- co(oth, "ns"); n <- y + fl(oth, "ns", "B")
g <- glm(cbind(y, n - y) ~ 1, family = quasibinomial); phi <- summary(g)$dispersion
y6 <- co(ctl, "ns"); n6 <- y6 + fl(ctl, "ns", "B"); grp <- factor(ctl == "H2AK119ubLateCtrl3")
g2 <- glm(cbind(y6, n6 - y6) ~ grp, family = quasibinomial)
cat("dispersion among other 5 controls (ns, flank B):", round(phi, 3), "\n")
s <- summary(g2)$coefficients
cat("Ctrl3 vs others, quasibinomial over 6 controls: log OR", round(s[2, 1], 3), "SE", round(s[2, 2], 3), "t p", signif(s[2, 4], 3),
    "OR", round(exp(s[2, 1]), 3), "approx 95% CI", round(exp(s[2, 1] - 1.96 * s[2, 2]), 3), "-", round(exp(s[2, 1] + 1.96 * s[2, 2]), 3), "\n")
cat("per-control core/flankB (ns):", paste(ctl, round(co(ctl, "ns") / fl(ctl, "ns", "B"), 3)), "\n")
# 260812 i18 against adult H3K27ac (parquet, ns) and against a uniform-background expectation
v <- read.delim("v_260812.tsv"); rownames(v) <- v$library
i18c <- v["H3K27ac_i18_mut", "col_core"]; i18b <- v["H3K27ac_i18_mut", "col_Ld"] + v["H3K27ac_i18_mut", "col_R"]
ac <- paste0("H3K27acLateCtrl", 1:5); am <- paste0("H3K27acLateMut", 1:5)
add("260812 i18 vs adult H3K27ac ctrl (verifier BAM recount, st key)", "st/ns", "B", i18c, i18b, sum(co(ac, "ns")), sum(fl(ac, "ns", "B")))
add("260812 i18 vs adult H3K27ac mut", "st/ns", "B", i18c, i18b, sum(co(am, "ns")), sum(fl(am, "ns", "B")))
readable <- c(core = 2705, Ld = 2279, pr = 3707, R = 9447)
uni <- readable[["core"]] / (readable[["Ld"]] + readable[["R"]])
cat("uniform-background core/flankB expectation (readable bp):", round(uni, 4), "\n")
cat("i18 core/flankB:", round(i18c / i18b, 4), "ratio to uniform:", round(i18c / i18b / uni, 3),
    " exact 95% CI of i18 core fraction scaled:", paste(round(binom.test(i18c, i18c + i18b)$conf.int / (1 - binom.test(i18c, i18c + i18b)$conf.int) / uni, 3), collapse = "-"), "\n")
cat("adult H3K27ac controls core/flankB ratio to uniform:", round(sum(co(ac, "ns")) / sum(fl(ac, "ns", "B")) / uni, 3),
    "; adult mutants:", round(sum(co(am, "ns")) / sum(fl(am, "ns", "B")) / uni, 3), "\n")
for (lib in rownames(v)) cat(lib, "core/flankB to uniform:", round(v[lib, "col_core"] / (v[lib, "col_Ld"] + v[lib, "col_R"]) / uni, 3), "\n")
out <- do.call(rbind, res)
write.table(format(out, digits = 4), "v_ctrl3.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(format(out, digits = 3), row.names = FALSE)
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
