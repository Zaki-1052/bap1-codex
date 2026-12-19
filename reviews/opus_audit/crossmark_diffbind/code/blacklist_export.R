# research/reviews/opus_audit/crossmark_diffbind/code/blacklist_export.R
# Export the mm10 blacklist that DiffBind 3.16 applies by default (dba.analyze bBlacklist = TRUE;
# pv.blacklist loads GreyListChIP data/mm10.blacklist.RData). Output is 1-based GRanges coordinates.
load(system.file("data/mm10.blacklist.RData", package = "GreyListChIP"))
print(mm10.blacklist)
x <- as.data.frame(mm10.blacklist)
write.table(x[, 1:3], "/data2/codex/research/reviews/opus_audit/crossmark_diffbind/results/mm10_blacklist_greylistchip.bed",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
