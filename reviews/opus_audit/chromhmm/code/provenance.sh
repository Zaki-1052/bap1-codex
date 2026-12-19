#!/usr/bin/env bash
# research/reviews/opus_audit/chromhmm/code/provenance.sh
# File-level provenance of the four 251230 ChromHMM state BEDs: copies and checksums, state label and
# colour in each file, and the ChromHMM colour palette of 12-, 15- and 18-state models on this instance
# (from the Hi-C project's dense BEDs), which identifies the number of states of the source model.
# Also extracts the ChromHMM methods paragraph of Parmar et al. 2025 (PMC12500107, CC BY) from the
# PMC open-access XML downloaded into scratch. Read-only on all lab paths.
set -u
OUT=${1:-results}
SCR=/data2/codex/work/scratch/opus_audit/chromhmm
mkdir -p "$OUT"
{
echo "# $(date -u +%FT%TZ) provenance.sh"
echo "## copies and md5"
md5sum /data/rs_256/genomewide_plots/251230-Challana-*.bed \
       /data2/rs_256/hic/cool/mariner_hi-c/peaks/251230-Challana-*.bed \
       /data2/codex/repos/mariner_hi-c/peaks/251230-Challana-*.bed \
       /data2/codex/repos/loop-class/heatmaps/251230-Challana-*.bed
echo "## mtime"
ls -l --time-style=+%F /data/rs_256/genomewide_plots/251230-Challana-*.bed
echo "## label and colour in each state BED (unique col4, col9)"
for f in /data/rs_256/genomewide_plots/251230-Challana-*.bed; do
  printf '%s\t' "$(basename "$f")"; cut -f4,9 "$f" | sort -u | tr '\n' ' '; echo
done
echo "## ChromHMM palette by model size (state<TAB>colour) from Hi-C dense BEDs"
H=/data2/rs_256/hic/cool/mariner_hi-c/cluster/outputs/bap1_late
for f in $H/chromHMM/learned_model/cerebellum_late_12_dense.bed \
         $H/chromHMM_9mark_intersect/learned_model_15/cerebellum_late_15_dense.bed \
         $H/chromHMM_9mark_intersect/learned_model_18/cerebellum_late_18_dense.bed; do
  printf '%s\t' "$(basename "$f")"; awk 'NR>1{print $4":"$9}' "$f" | sort -u -t: -k1,1n | tr '\n' ' '; echo
done
echo "## chromosomes present in state BEDs (Hi-C models use chr1-19,X,Y only)"
cat /data/rs_256/genomewide_plots/251230-Challana-*.bed | cut -f1 | sort | uniq -c | sort -k2,2V | awk '{printf "%s:%s ",$2,$1}'; echo
echo "## deepTools matrices that use the state BEDs (region counts and sample labels)"
for m in /data/rs_256/genomewide_plots/*/matrix_*state*.gz; do
  printf '%s\t' "$m"
  zcat "$m" | head -1 | /data2/codex/work/environments/astra/bin/python -I -c "import sys,json;j=json.loads(sys.stdin.readline()[1:]);print(j['group_boundaries'][-1], len(j['sample_labels']), j['sample_labels'][0], j['upstream'][0], j['bin size'][0])"
done
} > "$OUT/provenance.txt" 2>&1
# Parmar et al. 2025 ChromHMM methods text (downloaded XML in scratch; md5 recorded)
if [ -s "$SCR/dl_parmar/PMC12500107.1.xml" ]; then
  md5sum "$SCR/dl_parmar/PMC12500107.1.xml" "$SCR/dl_parmar/pgen.1011843.g006.jpg" > "$OUT/parmar_chromhmm_methods.txt"
  /data2/codex/work/environments/astra/bin/python -I - "$SCR/dl_parmar/PMC12500107.1.xml" >> "$OUT/parmar_chromhmm_methods.txt" <<'EOF'
import re, sys
t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", open(sys.argv[1]).read()))
for key in ["Chromatin hidden Markov model For each", "Next, we employed Hidden Markov Modeling", "(E) 15-state Chromatin Hidden Markov"]:
    i = t.find(key)
    print("\n---", key, "---\n", t[i:i + 1300] if i >= 0 else "NOT FOUND")
EOF
fi
echo done
