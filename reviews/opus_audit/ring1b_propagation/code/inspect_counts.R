# research/reviews/opus_audit/ring1b_propagation/code/inspect_counts.R
# Diagnose why the 8-library recount (dba.count with peaks=consensus, summits=FALSE) differs from DiffBind's
# own 3rep counts, and confirm which counts DiffBind's DESeq2 used (an3$DESeq2$DEdata).
suppressPackageStartupMessages({library(DiffBind); library(DESeq2)})
sc <- "/data2/codex/work/scratch/opus_audit/ring1b_propagation/"
an3 <- readRDS(paste0(sc, "an3.rds")); db8 <- readRDS(paste0(sc, "db8.rds"))
dd <- an3$DESeq2$DEdata
cat("DESeq2 object class:", class(dd), " dim:", dim(dd), "\n")
print(head(counts(dd)))
print(sizeFactors(dd))
p3 <- an3$peaks[[1]]; p8 <- db8$peaks[[1]]
print(head(p3)); print(head(p8))
cat("an3 config singleEnd/fragments:", unlist(an3$config[c("singleEnd", "fragments", "mapQCth", "bRemoveDuplicates", "bUseSummarizeOverlaps")]), "\n")
cat("db8 config:", unlist(db8$config[c("singleEnd", "fragments", "mapQCth", "bRemoveDuplicates", "bUseSummarizeOverlaps")]), "\n")
k3 <- paste(p3[[1]], p3[[2]], p3[[3]]); k8 <- paste(p8[[1]], p8[[2]], p8[[3]])
m <- match(k3, k8)
r <- p3$Reads / p8$Reads[m]
cat("ratio 3rep/8lib Reads for ctrl1: quantiles\n"); print(quantile(r, c(0, .01, .25, .5, .75, .99, 1), na.rm = TRUE))
cat("start offsets: are 8-lib starts = 3rep starts - 1 ?", sum(!is.na(match(paste(p3[[1]], p3[[2]] - 1, p3[[3]]), k8))), "\n")
print(an3$summits); print(names(an3))
