# research/reviews/opus_audit/norm_compare/verify/code/csif_turns_check.R
# ChIPseqSpikeInFree CalculateSF on the unit's and my 10 kb ESC H2AK119ub parsed matrices (max abs difference
# 9e-6 in cumulative read fraction; 231,395 vs 231,389 blocks): compare TURNS and SLOPE per library.
src <- "/data2/codex/work/scratch/opus_audit/norm_compare/ext/csif/src/ChIPseqSpikeInFree-master/R/ChIPseqSpikeInFree.R"
env <- new.env(); sys.source(src, envir = env)
files <- c(unit = "/data2/codex/work/scratch/opus_audit/norm_compare/csif_bins/esc_H2AK119ub_bin10000_parsedMatrix.txt",
           verify = "/data2/codex/work/scratch/opus_audit/norm_compare_verify/csif/esc_H2AK119ub_10k_parsedMatrix.txt")
ids <- c("WT-plus-EV-H2AK119ub1", "WT-EV-H2AK119Ub1-rep2", "BAP1-KO-plus-EV-H2AK119ub1", "Bap1KO-EV-H2AK119Ub1-rep2")
meta <- data.frame(ID = ids, ANTIBODY = "ub", GROUP = c("ctrl", "ctrl", "mut", "mut"), stringsAsFactors = FALSE)
rownames(meta) <- ids
out <- list()
for (nm in names(files)) {
  d <- read.delim(files[[nm]], check.names = FALSE)
  sf <- env$CalculateSF(data = d, metaFile = meta)
  out[[nm]] <- data.frame(source = nm, ID = sf$ID, SLOPE = as.numeric(sf$SLOPE), TURNS = sf$TURNS, QC = sf$QC)
}
r <- do.call(rbind, out); print(r, row.names = FALSE)
write.table(r, "/data2/codex/research/reviews/opus_audit/norm_compare/verify/results/csif_turns_check.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
