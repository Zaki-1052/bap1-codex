#!/bin/bash
# research/reviews/opus_audit/align_filters/verify/code/dump_diffbind_source.sh
# Prints the DiffBind 3.16.0 internals that decide MAPQ filtering and counting mode (lab env, unchanged),
# and greps the lab DPA scripts for any override of those settings.
RS=/home/ubuntu/miniconda3/envs/diffbind/bin/Rscript
OUT=${1:-.}
echo "[$(date -u '+%F %T UTC')] start"
$RS -e 'suppressMessages(library(DiffBind)); cat("DiffBind", as.character(packageVersion("DiffBind")), "\n"); for (f in c("pv.check","pv.counts","pv.DEinitDESeq2","pv.DESeq2")) { cat("#####", f, "\n"); print(get(f, envir=asNamespace("DiffBind"))) }' > $OUT/diffbind_internal_src.txt 2>&1
$RS -e 'suppressMessages(library(DiffBind)); print(DiffBind::dba.count)' > $OUT/dba_count_src.txt 2>&1
echo "-- pv.check mapQCth default:"; grep -n -A1 "is.null(pv\$config\$mapQCth)" $OUT/diffbind_internal_src.txt
echo "-- pv.counts summits handling:"; grep -n -B1 -A3 "bLowMem <- bRecentered" $OUT/diffbind_internal_src.txt
echo "-- dba.count passes mapQCth and bUseSummarizeOverlaps:"; grep -n "mapQCth = DBA\|minMappingQuality = mapQCth\|bLowMem = bUseSummarizeOverlaps\|bUseSummarizeOverlaps = TRUE\|bRemoveDuplicates = FALSE" $OUT/dba_count_src.txt
echo "-- lab DPA scripts: dba.count calls and any config/mapQCth/duplicate overrides:"
grep -n "dba.count\|mapQCth\|bRemoveDuplicates\|bUseSummarizeOverlaps\|\$config" /data2/rs_256/workdir/DPA/*.R
echo "[$(date -u '+%F %T UTC')] end"
