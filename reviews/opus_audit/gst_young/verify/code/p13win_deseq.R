# research/reviews/opus_audit/gst_young/verify/code/p13win_deseq.R
# GY2 check: calls made by the adult 7 v 7 (lab design ~cond) and by P13 5 v 5 on the lab's P13 401 bp windows
# (autosomal), from the independent featureCounts pass. DiffBind-equivalent DESeq2 (fitType local, Wald,
# results() defaults, NA padj -> 1). Two library-size definitions:
#   "diffbind": DiffBind 'Reads' (lab P13 object / gst_scale lib_table; checked here against the adult size
#               factors recovered from the lab's own normalized counts)
#   "fc_q15":   featureCounts MAPQ>=15 fragments on chr1-19 + chrX (own).
suppressMessages({library(DESeq2); library(data.table)})
SCR <- "/data2/codex/work/scratch/opus_audit/gst_young_verify"
RES <- "/data2/codex/research/reviews/opus_audit/gst_young/verify/results"
fc <- fread(file.path(SCR, "fc_p13win.txt"), skip = 1)
bams <- grep("\\.bam$", names(fc), value = TRUE)
lab_of <- function(p) {
  n <- basename(p)
  m <- regmatches(n, regexec("^(\\d{6})_index_(\\d+)_Bap1_Math1_(P13|P90|adult)_(ctrl|mut)(\\d)_GST", n))[[1]]
  grp <- if (m[4] == "P13") "P13" else paste0("a", m[2])
  data.table(bam = n, run = m[2], grp = grp, genotype = m[5], rep = m[6], lib = paste0(grp, "_", m[5], m[6]))
}
L <- rbindlist(lapply(bams, lab_of))
X <- as.matrix(fc[, ..bams]); colnames(X) <- L$lib; rownames(X) <- fc$Geneid; storage.mode(X) <- "integer"
cat("P13 windows", nrow(X), "\n")
# library sizes
own <- fread(file.path(RES, "fc_libraries.tsv"))[, .(lib, tot_autX)]
aud <- fread("/data2/codex/research/reviews/opus_audit/gst_young/results/library_table.tsv", colClasses = list(character = "batch"))
aud[, lib := paste0(ifelse(stage == "adult", paste0("a", batch), stage), "_", genotype, replicate)]
L <- merge(L, own, by = "lib", sort = FALSE); L <- merge(L, aud[, .(lib, diffbind_libsize)], by = "lib", sort = FALSE)
L <- L[match(colnames(X), lib)]
stopifnot(all(L$lib == colnames(X)))
# check diffbind_libsize against the lab's recovered adult size factors (ratio should be constant)
sf <- fread(file.path(RES, "lab_adult_sizefactors.tsv"))
key <- c(S47ctrl1 = "a250724_ctrl1", S48mut1 = "a250724_mut1", S49ctrl2 = "a250724_ctrl2", S50mut2 = "a250724_mut2")
for (i in 1:5) { key[paste0("S", 2 * i - 1, "ctrl", i)] <- paste0("a250917_ctrl", i); key[paste0("S", 2 * i, "mut", i)] <- paste0("a250917_mut", i) }
chk <- data.table(lab = sf$lib, f = sf$f, lib = key[sf$lib])
chk <- merge(chk, L[, .(lib, diffbind_libsize)], by = "lib")
chk[, f_from_libsize := diffbind_libsize / mean(diffbind_libsize)]
chk[, rel_diff := f_from_libsize / f - 1]
print(chk); cat("max |rel diff| diffbind_libsize vs lab size factors:", max(abs(chk$rel_diff)), "\n")
fwrite(chk, file.path(RES, "libsize_vs_lab_sizefactors.tsv"), sep = "\t")
fit <- function(idx, design, cd, ls) {
  Xi <- X[, idx]; keep <- rowSums(Xi) > 0
  dds <- DESeqDataSetFromMatrix(Xi[keep, ], cd, design)
  sizeFactors(dds) <- ls / mean(ls)
  dds <- suppressMessages(estimateDispersions(dds, fitType = "local", quiet = TRUE))
  dds <- nbinomWaldTest(dds, quiet = TRUE)
  r <- results(dds, name = "cond_mut_vs_ctrl"); p <- r$padj; p[is.na(p)] <- 1
  c(n_tested = nrow(r), calls = sum(p < 0.05), up = sum(p < 0.05 & r$log2FoldChange > 0),
    down = sum(p < 0.05 & r$log2FoldChange < 0), min_padj = min(p))
}
rows <- list()
for (lsdef in c("diffbind", "fc_q15")) {
  lsz <- if (lsdef == "diffbind") L$diffbind_libsize else L$tot_autX
  for (des in c("adult14_cond", "adult14_run_cond", "P13_cond")) {
    idx <- if (des == "P13_cond") which(L$grp == "P13") else which(L$grp %in% c("a250724", "a250917"))
    cd <- data.frame(row.names = L$lib[idx], cond = factor(L$genotype[idx], levels = c("ctrl", "mut")), run = factor(L$run[idx]))
    dsg <- if (des == "adult14_run_cond") ~run + cond else ~cond
    k <- fit(idx, dsg, cd, lsz[idx])
    rows[[length(rows) + 1]] <- data.table(region_set = "lab P13 windows (autosomal)", libsize = lsdef, design = des, t(k))
    print(rows[[length(rows)]])
  }
}
out <- rbindlist(rows)
fwrite(out, file.path(RES, "p13win_calls.tsv"), sep = "\t")
print(out)
