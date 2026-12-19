#!/usr/bin/env bash
# research/reviews/opus_audit/offset_consumers/code/search.sh
# Record of the searches used to find readers of the lab's percentile-normalized tracks (run from /data2/codex).
# The lists produced on December 19, 2026 are saved in ../results/search/. Re-running writes to $OUT.
set -euo pipefail
cd /data2/codex
OUT=${OUT:-/data2/codex/work/scratch/opus_audit/offset_consumers}
mkdir -p "$OUT"
INC=(--include='*.py' --include='*.R' --include='*.r' --include='*.Rmd' --include='*.sh' --include='*.sb' --include='*.smk' --include='*.ipynb')
# 1. generic bigWig readers and track-name strings in research/ and the three repos (280 files)
grep -rIl "${INC[@]}" -E 'pyBigWig|rtracklayer|import\.bw|BigWigFile|bigWigAverageOverBed|computeMatrix|multiBigwigSummary|bamCompare|bigwigCompare|bwtool|rnorm|_norm\.bw|genomewide_plots|chromatin_tracks' \
  research repos/early-modality repos/mariner_hi-c repos/emseq-repo > "$OUT/candidate_files.txt" || true
# 2. explicit track paths/names (lines), excluding vendored ALLCools
grep -rInE "${INC[@]}" --include='*.yaml' --include='*.yml' --include='*.tsv' --include='*.json' \
  'genomewide_plots|rnorm|media/rs_256/normalization|chromatin_tracks|early-tp/|sdsc/bigwigs|peaks/bws|bws/|H2AK119ubCtrl|H3K27acCtrl|ATACctrl|H3K27me3[cC]trl|MeCP2Ctrl|H3K4me3Ctrl|H3K27me1Ctrl|H3K36me3Ctrl|260204_ap_bap1|H2Az_early|_norm\.bw' \
  research repos/early-modality repos/mariner_hi-c repos/emseq-repo 2>/dev/null | grep -v '/ALLCools/' | grep -vE '^research/manifests/chromatin_tracks.tsv' > "$OUT/path_refs.txt" || true
# 3. repo candidates = repo files from 1 plus files with explicit path hits from 2 (197 files)
{ grep -E '^repos/' "$OUT/candidate_files.txt" | grep -v ALLCools; cut -d: -f1 "$OUT/path_refs.txt" | grep '^repos/'; } | sort -u > "$OUT/repo_candidates.txt"
# 4. Astra/Opus users of the shared core readers (230) and of track columns (255)
grep -rlE --include='*.py' --include='*.R' 'from measure import|import measure|get_signal\(|retained/regions|regions/tiles|BASE/"tiles"|fetch\(|track_order\(|tracks\(\)|chromatin_tracks|\.h5"' research \
  | grep -v '^research/code/core' | sed 's|^research/|./|' | sort > "$OUT/astra_core_consumers.txt" || true
(cd research && grep -rlE --include='*.py' --include='*.R' "(adult|P12|P13|early)_(ub|ac|me3|atac|ring|gst|k36me2|k36me3|z|zac|zub|ctcf|k4|k27me1)_(ctrl|mut)|mark *== *[\"'](ub|ac|me3|atac|ring|gst|k36me2|k36me3|z|zac|zub|ctcf|k4|k27me1)|\.mark|\[.mark.\]|track_order|tracks\(\)" . \
  | grep -v '^./code/core' | sort > "$OUT/track_column_users.txt") || true
# 5. thresholds on track-derived change variables in Astra code
(cd research/investigations && grep -rnE "(ub|k36me2|k36me3|z|zub|zac|gst|ring|me3|ac|k27|me1|atac|k4)(12)?_d\b *(>=|<=|>|<)|_d\.values *(>=|<=|>|<)|_d\.(gt|lt|ge|le)\(" --include=*.py . | grep -v '/earlier/' > "$OUT/thresholds.txt") || true
# 6. lab Hi-C paper tree
(cd /data2/rs_256/hic/cool/paper && grep -rIlE --include='*.py' --include='*.R' --include='*.r' --include='*.ipynb' --include='*.sh' --include='*.sb' \
  'pyBigWig|rtracklayer|import\.bw|bigWigAverageOverBed|computeMatrix|multiBigwigSummary|bwtool|rnorm|genomewide_plots|\.bw' . > "$OUT/hic_paper_candidates.txt") || true
wc -l "$OUT"/*.txt
