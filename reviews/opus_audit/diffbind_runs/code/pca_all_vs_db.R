# research/reviews/opus_audit/diffbind_runs/code/pca_all_vs_db.R
# P12 H2AK119ub (run 250823 replay): sample scores on the PCA that DiffBind draws
# with all consensus sites versus only the FDR<0.05 sites of the contrast
# (what the lab scripts draw: dba.plotPCA(dbAnalyze, contrast=1)).
# Reports per-sample PC1/PC2 with genotype and collection run (230815 vs 241206).
suppressMessages({library(DiffBind); library(BiocParallel)})
register(SerialParam())
args <- commandArgs(trailingOnly = TRUE)
dbF <- readRDS(args[1]); outdir <- args[2]
dbF$config$RunParallel <- FALSE
dbF <- dba.contrast(dbF, categories = DBA_CONDITION, minMembers = 2)
dbFa <- dba.analyze(dbF, bParallel = FALSE)
batch <- c(ctrl1 = "230815", mut1 = "230815", ctrl2 = "230815", mut2 = "230815",
           ctrl3 = "241206", mut3 = "241206", ctrl4 = "241206", mut4 = "241206")
score <- function(pd, label) {
  x <- pd$binding[, 4:ncol(pd$binding), drop = FALSE]
  x <- log2(x + 1)                       # DiffBind PCA uses log2 normalized counts
  pc <- prcomp(t(x))
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  d <- data.frame(set = label, sites = nrow(x), sample = rownames(pc$x),
                  genotype = sub("[0-9]+$", "", rownames(pc$x)), run = batch[rownames(pc$x)],
                  PC1 = round(pc$x[, 1], 2), PC2 = round(pc$x[, 2], 2), PC1_pct = ve[1], PC2_pct = ve[2])
  print(d, row.names = FALSE); d
}
all <- DiffBind:::pv.getPlotData(dbFa, attributes = DBA_CONDITION, method = DBA_DESEQ2, th = 0.05, bLog = TRUE)
db  <- DiffBind:::pv.getPlotData(dbFa, contrast = 1, method = DBA_DESEQ2, th = 0.05, bUsePval = FALSE, bLog = TRUE)
for (o in list(all, db)) colnames(o$binding)[4:ncol(o$binding)] <- dbFa$samples$SampleID
r <- rbind(score(all, "all consensus sites"), score(db, "contrast=1, FDR<0.05 sites"))
write.table(r, file.path(outdir, "pca_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
