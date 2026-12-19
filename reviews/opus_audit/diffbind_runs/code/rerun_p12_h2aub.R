# research/reviews/opus_audit/diffbind_runs/code/rerun_p12_h2aub.R
# Replay of the lab's P12 H2AK119ub DiffBind runs on the lab BAMs and SEACR
# peaks named in DPA/samplesheets/P12_K119ubsamples_instance.csv (copied to
# scratch; DPA is read-only). Questions:
#  1. Does summits=TRUE with DiffBind's own consensus (ap_ml_diffbind.R) reproduce
#     early/250823_Bap1_early_K119ub (39,337 regions, 2,838 FDR<0.05)?
#  2. Does a summits=200 recount (DiffBind default; diffbind.R as it must have been
#     when the 401 bp tables were written) reproduce early/261008_P12K119ub_originaldb
#     (39,456 rows, 6 FDR<0.05)?
#  3. Which normalization does the default dba.analyze apply?
#  4. Which sites does dba.plotPCA(contrast=1) use?
# Run serially (shared machine). Usage: Rscript rerun_p12_h2aub.R <sheet.csv> <outdir>
suppressMessages({library(DiffBind); library(BiocParallel)})
register(SerialParam())
args <- commandArgs(trailingOnly = TRUE)
sheet <- args[1]; outdir <- args[2]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
stamp <- function(m) cat(format(Sys.time(), tz = "UTC", usetz = TRUE), m, "\n")
stamp(paste("DiffBind", packageVersion("DiffBind"), "R", R.version.string))
samples <- read.csv(sheet, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
print(samples[, c("SampleID", "Condition", "Replicate")])
stopifnot(all(file.exists(samples$bamReads)), all(file.exists(samples$Peaks)))
db <- dba(sampleSheet = samples)
db$config$RunParallel <- FALSE
db$config$cores <- 1
print(db)

## 1. full peaks (summits=TRUE), DiffBind consensus minOverlap=2
stamp("count summits=TRUE")
dbF <- dba.count(db, summits = TRUE, bParallel = FALSE)
saveRDS(dbF, file.path(outdir, "dbF_counted_summitsTRUE.rds"))
dbF$config$RunParallel <- FALSE
dbF <- dba.contrast(dbF, categories = DBA_CONDITION, minMembers = 2)
stamp("analyze full")
dbFa <- dba.analyze(dbF, bParallel = FALSE)
print(dbFa)
nF <- dba.normalize(dbFa, bRetrieve = TRUE)
capture.output(str(nF), file = file.path(outdir, "normalize_full.txt"))
print(nF)
repF <- dba.report(dbFa, contrast = 1, th = 1, DataType = DBA_DATA_GRANGES)
write.table(as.data.frame(repF), file.path(outdir, "rerun_full_results.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
stamp(sprintf("full: rows=%d FDR<0.05=%d up=%d down=%d", length(repF), sum(repF$FDR < 0.05),
              sum(repF$FDR < 0.05 & repF$Fold > 0), sum(repF$FDR < 0.05 & repF$Fold < 0)))
## 4. PCA site sets: all consensus sites vs contrast=1 (th=0.05)
png(file.path(outdir, "rerun_full_PCA_contrast1.png")); try(dba.plotPCA(dbFa, contrast = 1)); dev.off()
png(file.path(outdir, "rerun_full_PCA_allsites.png")); try(dba.plotPCA(dbFa, attributes = DBA_CONDITION)); dev.off()
pdF <- DiffBind:::pv.getPlotData(dbFa, contrast = 1, th = 0.05, method = DBA_DESEQ2, bUsePval = FALSE, bLog = TRUE)
stamp(sprintf("PCA with contrast=1 uses %d sites (all consensus sites: %d)", nrow(pdF$binding), nrow(dbFa$binding)))

## 2. 401 bp windows: recount the same consensus re-centred on summits (summits=200)
stamp("count summits=200")
dbS <- dba.count(db, summits = 200, bParallel = FALSE)
saveRDS(dbS, file.path(outdir, "dbS_counted_summits200.rds"))
dbS$config$RunParallel <- FALSE
dbS <- dba.contrast(dbS, categories = DBA_CONDITION, minMembers = 2)
stamp("analyze 401")
dbSa <- dba.analyze(dbS, bParallel = FALSE)
print(dbSa)
nS <- dba.normalize(dbSa, bRetrieve = TRUE)
capture.output(str(nS), file = file.path(outdir, "normalize_401.txt"))
repS <- dba.report(dbSa, contrast = 1, th = 1, DataType = DBA_DATA_GRANGES)
write.table(as.data.frame(repS), file.path(outdir, "rerun_401_results.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
stamp(sprintf("401: rows=%d FDR<0.05=%d up=%d down=%d", length(repS), sum(repS$FDR < 0.05),
              sum(repS$FDR < 0.05 & repS$Fold > 0), sum(repS$FDR < 0.05 & repS$Fold < 0)))
png(file.path(outdir, "rerun_401_PCA_allsites.png")); try(dba.plotPCA(dbSa, attributes = DBA_CONDITION)); dev.off()
capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo.txt"))
stamp("done")
