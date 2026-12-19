# reviews/opus_audit/chipseeker/verify/code/rerun_chipseeker.R
# Independent ChIPseeker spot check for the chipseeker verification.
#  (a) random 3,000-row samples (seed 20261219) of the lab's 401 bp windows from the adult H2AK119ub and
#      adult ATAC workbooks, annotated at tssRegion c(-1000,1000) and c(-3000,3000); compare the full
#      annotation string with the lab's column.
#  (b) generation A adult H2AK119ub v2 (summits=200 DiffBind table, no header) at +-1 kb, to check the
#      auditor's claim that the 1D promoter log OR stays positive in the older run (0.42).
# Inputs are read-only; coordinates are 1-based inclusive as DiffBind wrote them.
# Usage: Rscript --vanilla rerun_chipseeker.R <scratch_dir> <results_dir>
suppressPackageStartupMessages({
  library(ChIPseeker); library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(GenomicRanges)
  library(data.table)
})
args <- commandArgs(trailingOnly = TRUE); stopifnot(length(args) == 2)
S <- args[1]; R <- args[2]
cat("UTC start", format(Sys.time(), tz = "UTC"), "\n")
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
set.seed(20261219)
out <- list()
for (lab in c("adult_H2AK119ub", "adult_ATAC")) {
  x <- fread(file.path(S, "inputs", paste0(lab, ".tsv.gz")))
  x <- x[seqnames %in% c(paste0("chr", 1:19), "chrX")]
  x <- x[sample(.N, 3000)]
  gr <- GRanges(x$seqnames, IRanges(x$start, x$end))
  for (tss in c(1000, 3000)) {
    a <- as.data.frame(suppressMessages(annotatePeak(gr, tssRegion = c(-tss, tss), TxDb = txdb, verbose = FALSE)))
    stopifnot(nrow(a) == nrow(x), all(a$start == x$start), all(as.character(a$seqnames) == x$seqnames))
    exact <- sum(a$annotation == x$annotation)
    top <- sum(sub(" \\(.*", "", a$annotation) == sub(" \\(.*", "", x$annotation))
    dist <- sum(a$distanceToTSS == x$distanceToTSS)
    cat(sprintf("%s tss=%d n=%d exact=%d top=%d distance_equal=%d new_promoter=%d lab_promoter=%d\n", lab, tss,
                nrow(x), exact, top, dist, sum(grepl("^Promoter", a$annotation)), sum(grepl("^Promoter", x$annotation))))
    out[[length(out) + 1]] <- data.table(set = lab, tss = tss, n = nrow(x), exact = exact, top = top,
                                         distance_equal = dist)
  }
}
fwrite(rbindlist(out), file.path(R, "chipseeker_spotcheck.tsv"), sep = "\t")

# (b) generation A v2
g <- fread("/data2/rs_256/workdir/DPA/fin_forfigures/H2AK119ub_adult_BAP1_v2/H2AK119ub_adult_BAP1_v2_diffbind_results.txt",
           header = FALSE)
setnames(g, c("seqnames", "start", "end", "width", "strand", "Conc", "Conc_g1", "Conc_g2", "Fold", "p", "FDR"))
cat("genA v2 rows", nrow(g), " corr(Fold, Conc_g1-Conc_g2)", cor(g$Fold, g$Conc_g1 - g$Conc_g2), "\n")
g <- g[seqnames %in% c(paste0("chr", 1:19), "chrX")]
gr <- GRanges(g$seqnames, IRanges(g$start, g$end))
a <- as.data.frame(suppressMessages(annotatePeak(gr, tssRegion = c(-1000, 1000), TxDb = txdb, verbose = FALSE)))
stopifnot(nrow(a) == nrow(g), all(a$start == g$start))
g[, prom := grepl("^Promoter", a$annotation)]
g[, cls := ifelse(FDR < 0.05, ifelse(Fold > 0, "up", "down"), "unchanged")]
tab <- g[, .(n = .N, prom = sum(prom)), by = cls]
print(tab)
pd <- g[prom & cls == "down", .N]; pn <- g[prom & cls != "down", .N]
od <- g[!prom & cls == "down", .N]; on <- g[!prom & cls != "down", .N]
cat(sprintf("genA v2 P(down|promoter)=%d/%d  P(down|other)=%d/%d  logOR=%.3f\n", pd, pd + pn, od, od + on,
            log(pd * on / (pn * od))))
fwrite(tab, file.path(R, "genA_v2_promoter_counts.tsv"), sep = "\t")
cat("UTC end", format(Sys.time(), tz = "UTC"), "\n")
print(sessionInfo())
