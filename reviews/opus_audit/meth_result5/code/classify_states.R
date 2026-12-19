# research/reviews/opus_audit/meth_result5/code/classify_states.R
# Reproduces the lab's 7-category chromatin-state classification
# (_shared_config.R::classify_chromatin_state) for three genomic units and
# writes per-unit tables for the denominator audit of Methylation Result 5:
#   1. run-5 gene-body DMR records (sections 10, 22, 30): lab convention
#      (BED start used as 1-based start; TSS = genes(txdb) start).
#   2. run-5 promoter (1 kb upstream) and TSS-region DMR records: the actual
#      promoter unit, classified on the promoter interval itself.
#   3. All tested MeCP2-GST DiffBind peaks (section 63 convention:
#      TSS = promoters(txdb, upstream = 0, downstream = 1)), including the
#      below-threshold peaks that section 63 never examined.
# Read-only on all inputs. Usage: run_r.sh classify_states.R <codex root> <out dir>
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(GenomicFeatures)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
  library(dplyr)
})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
root <- normalizePath(args[1L], mustWork = TRUE)
out <- args[2L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
cat("Start", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")

repo <- file.path(root, "repos", "mariner_hi-c")
ds <- file.path(repo, "biomodal", "downstream")
res <- file.path(ds, "modality", "outputs", "run-5", "outputs_CG", "Results")
dmr_paths <- list(
  gene_mc  = file.path(res, "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818/DMR_mc_control__mutant_20260402_191818.bed"),
  gene_hmc = file.path(res, "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818/DMR_hmc_control__mutant_20260402_191818.bed"),
  prom_mc  = file.path(res, "gencode.vM25.mouse.promoters.annotation/DMR_20260402_192045/DMR_mc_control__mutant_20260402_192045.bed"),
  prom_hmc = file.path(res, "gencode.vM25.mouse.promoters.annotation/DMR_20260402_192045/DMR_hmc_control__mutant_20260402_192045.bed"),
  tss_mc   = file.path(res, "gencode.vM25.mouse.tss_region.annotation/DMR_20260402_192302/DMR_mc_control__mutant_20260402_192302.bed"),
  tss_hmc  = file.path(res, "gencode.vM25.mouse.tss_region.annotation/DMR_20260402_192302/DMR_hmc_control__mutant_20260402_192302.bed")
)
chip_files <- list(
  ctcf     = file.path(repo, "peaks/CTCF.bed"),
  h3k27ac  = file.path(repo, "peaks/beds/H3K27acCerebellumLate2.bed"),
  h3k27me3 = file.path(repo, "peaks/beds/H3K27me3CerebellumLate1.bed"),
  h3k4me1  = file.path(repo, "peaks/beds/H3K4me1CerebellumLate1.bed"),
  h3k4me3  = file.path(repo, "peaks/beds/H3K4me3CerebellumLate2.bed"),
  bivalent = file.path(repo, "peaks/beds/Bivalent_Cerebellum_Late.bed")
)
gst_path <- file.path(repo, "peaks/mecp2/MeCP2_annotated.txt")
stopifnot(all(file.exists(unlist(dmr_paths))), all(file.exists(unlist(chip_files))),
          file.exists(gst_path))
STATE_ORDER <- c("Active_Promoter", "Repressed_Promoter", "Bivalent_Promoter",
                 "Polycomb", "Active_Enhancer", "Poised_Enhancer", "Unmarked")

# --- Lab helpers, copied verbatim in logic from _shared_config.R ----------
load_dmr_bed <- function(filepath) {
  df <- read.table(filepath, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                   fill = TRUE, quote = "")
  stopifnot(ncol(df) == 14L)
  colnames(df) <- c("chr", "start", "end", "num_contexts", "mean_coverage",
                    "mean_mod_group1", "mean_mod_group2", "mod_fold_change",
                    "mod_difference", "test_statistic", "dmr_pvalue", "dmr_qvalue",
                    "annotation", "gene")
  if (!grepl("^chr", df$chr[1])) df$chr <- paste0("chr", df$chr)
  for (col in c("start", "end", "num_contexts", "mean_coverage", "mean_mod_group1",
                "mean_mod_group2", "mod_difference", "dmr_qvalue")) {
    df[[col]] <- as.numeric(df[[col]])
  }
  df$significant <- df$dmr_qvalue < 0.05
  df
}
dedup_by_gene <- function(df) {
  df %>% group_by(gene) %>% slice_min(dmr_qvalue, n = 1, with_ties = FALSE) %>% ungroup()
}
load_chip <- function(p) {
  d <- read.table(p, sep = "\t", header = FALSE, stringsAsFactors = FALSE, quote = "")
  GRanges(d$V1, IRanges(d$V2, d$V3))
}
classify <- function(ov, dist, thr = 2000) {
  n <- nrow(ov); s <- rep("Unmarked", n)
  near <- !is.na(dist) & dist <= thr
  far <- is.na(dist) | dist > thr
  ap <- ov$H3K4me3 & !ov$H3K27me3 & near; s[ap] <- "Active_Promoter"
  rp <- !ap & ov$H3K27me3 & !ov$H3K27ac & near; s[rp] <- "Repressed_Promoter"
  bv <- !ap & !rp & ov$Bivalent; s[bv] <- "Bivalent_Promoter"
  pc <- !ap & !rp & !bv & ov$H3K27me3 & far; s[pc] <- "Polycomb"
  ae <- !ap & !rp & !bv & !pc & ov$H3K27ac & far; s[ae] <- "Active_Enhancer"
  pe <- !ap & !rp & !bv & !pc & !ae & ov$H3K4me1 & !ov$H3K27ac & !ov$H3K27me3 & far
  s[pe] <- "Poised_Enhancer"
  factor(s, levels = STATE_ORDER)
}
chip <- lapply(chip_files, load_chip)
cat("Peaks:", paste(names(chip), lengths(chip), sep = "=", collapse = " "), "\n")
overlaps <- function(gr) {
  data.frame(CTCF = countOverlaps(gr, chip$ctcf) > 0,
             H3K27ac = countOverlaps(gr, chip$h3k27ac) > 0,
             H3K27me3 = countOverlaps(gr, chip$h3k27me3) > 0,
             H3K4me1 = countOverlaps(gr, chip$h3k4me1) > 0,
             H3K4me3 = countOverlaps(gr, chip$h3k4me3) > 0,
             Bivalent = countOverlaps(gr, chip$bivalent) > 0)
}
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
gene_tss <- resize(suppressMessages(genes(txdb)), width = 1, fix = "start")
tx_tss <- promoters(txdb, upstream = 0, downstream = 1)
nearest_dist <- function(gr, tss) {
  h <- distanceToNearest(gr, tss)
  d <- rep(NA_real_, length(gr)); d[queryHits(h)] <- mcols(h)$distance; d
}

# --- 1. Gene bodies, lab convention (section 10 / 22) ----------------------
annotate_dmr <- function(df, tss, lab_coords = TRUE) {
  st <- if (lab_coords) df$start else df$start + 1  # lab uses BED start as 1-based
  gr <- GRanges(df$chr, IRanges(st, df$end))
  ov <- overlaps(gr)
  dist <- nearest_dist(gr, tss)
  cbind(df, ov, distance_to_tss = dist,
        width_bp = df$end - df$start,
        chromatin_state = as.character(classify(ov, dist)))
}
gene_mc <- dedup_by_gene(load_dmr_bed(dmr_paths$gene_mc))
gene_hmc <- dedup_by_gene(load_dmr_bed(dmr_paths$gene_hmc))
cat(sprintf("Gene bodies: mc %d dedup genes (%d sig), hmc %d dedup genes (%d sig)\n",
            nrow(gene_mc), sum(gene_mc$significant), nrow(gene_hmc), sum(gene_hmc$significant)))
gm <- annotate_dmr(gene_mc, gene_tss, TRUE)
gh <- annotate_dmr(gene_hmc, gene_tss, TRUE)
write.table(gm, file.path(out, "gene_mc_states_labconv.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(gh, file.path(out, "gene_hmc_states_labconv.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Reproduce chromatin_state_summary.tsv (section 10: significant mC only)
sig <- gm[gm$significant, ]
sig$direction <- ifelse(sig$mod_difference > 0, "Hypermethylated", "Hypomethylated")
rep10 <- as.data.frame.matrix(table(factor(sig$chromatin_state, levels = STATE_ORDER), sig$direction))
rep10$chromatin_state <- rownames(rep10)
write.table(rep10, file.path(out, "section10_reproduction_counts.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
print(rep10)
cat(sprintf("Gene bodies with distance_to_tss <= 2 kb: %d of %d (distance 0: %d)\n",
            sum(gm$distance_to_tss <= 2000, na.rm = TRUE), nrow(gm),
            sum(gm$distance_to_tss == 0, na.rm = TRUE)))

# --- 2. Promoter (1 kb upstream) and TSS-region records ---------------------
# Promoter records are classified on the promoter interval itself with
# corrected half-open -> 1-based conversion. All records are TSS-proximal by
# construction, so distance is taken from the transcript TSS set.
for (unit in c("prom", "tss")) {
  for (mark in c("mc", "hmc")) {
    d <- load_dmr_bed(dmr_paths[[paste0(unit, "_", mark)]])
    a <- annotate_dmr(d, tx_tss, lab_coords = FALSE)
    write.table(a, file.path(out, sprintf("%s_%s_states.tsv", unit, mark)), sep = "\t",
                quote = FALSE, row.names = FALSE)
    cat(sprintf("%s %s: %d records, %d sig, distance<=2kb %d\n", unit, mark, nrow(a),
                sum(a$significant), sum(a$distance_to_tss <= 2000, na.rm = TRUE)))
  }
}

# --- 3. All tested MeCP2-GST peaks (section 63 convention) ------------------
gst <- read.delim(gst_path, quote = "", stringsAsFactors = FALSE, check.names = FALSE)
need <- c("seqnames", "start", "end", "Fold", "FDR", "Conc", "SYMBOL", "annotation", "distanceToTSS")
stopifnot(all(need %in% names(gst)))
gst$Fold <- as.numeric(gst$Fold); gst$FDR <- as.numeric(gst$FDR)
stopifnot(!anyNA(gst$Fold), !anyNA(gst$FDR))
gst$mecp2_class <- ifelse(gst$FDR < 0.05 & gst$Fold > 0, "MeCP2 Up",
                    ifelse(gst$FDR < 0.05 & gst$Fold < 0, "MeCP2 Down", "Not Significant"))
# Section 63 used Chr/Start/End as GRanges start/end directly (DiffBind
# coordinates are 1-based closed), so no conversion is applied here.
ggr <- GRanges(gst$seqnames, IRanges(gst$start, gst$end))
gov <- overlaps(ggr)
gdist <- nearest_dist(ggr, tx_tss)
gst_out <- data.frame(chr = gst$seqnames, start = gst$start, end = gst$end,
                      Fold = gst$Fold, FDR = gst$FDR, Conc = gst$Conc,
                      SYMBOL = gst$SYMBOL, annotation = gst$annotation,
                      mecp2_class = gst$mecp2_class, gov, dist_to_tss = gdist,
                      chromatin_state = as.character(classify(gov, gdist)))
write.table(gst_out, gzfile(file.path(out, "gst_peaks_states.tsv.gz")), sep = "\t",
            quote = FALSE, row.names = FALSE)
print(table(gst_out$chromatin_state, gst_out$mecp2_class))
cat("End", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
