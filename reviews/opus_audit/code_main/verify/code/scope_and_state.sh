#!/bin/bash
# research/reviews/opus_audit/code_main/verify/code/scope_and_state.sh
# Saved record of (a) the file states verified against and (b) the consumer greps behind the F1/F2 scope claims.
R=/data2/codex/research
echo "start $(date -u +%FT%TZ)"
echo "== mtimes"
ls -la --time-style=full-iso $R/code/opus/bam_fragments.py $R/investigations/temporal_order/code/temporal.py \
  $R/investigations/temporal_order/code/level_strata.py $R/investigations/ub_composition/code/compartment_axis.py \
  $R/investigations/ub_composition/code/composition.py $R/investigations/ub_composition/code/figure_main.py \
  $R/investigations/ub_composition/code/p99_other_marks.py $R/investigations/ub_composition/results/p99_other_marks_offsets.tsv \
  $R/investigations/ub_composition/results/superseded/p99_other_marks_offsets.float32_swapped.tsv $R/OPUS_REPORT.md
echo "== OPUS_REPORT line 60 and 109"; sed -n 60p $R/OPUS_REPORT.md | cut -c1-160; sed -n 109p $R/OPUS_REPORT.md
echo "== F1 consumers: readers of retained/opus/fragments (excluding fragments_me3_adult, opus_audit)"
grep -rn "retained/opus/fragments" --include=*.py --include=*.R --include=*.r --include=*.sh $R | grep -v "fragments_me3_adult" | grep -v "reviews/opus_audit"
echo "== other_assays input roots"
grep -n "REF_FRAGS\|SCRATCH\|PAIRS =" $R/investigations/ub_composition/other_assays/code/*.py | head -20
echo "== hox_snr_check / figure_polycomb inputs"
grep -n "read_csv\|read_parquet" $R/investigations/ub_composition/code/hox_snr_check.py $R/investigations/ub_composition/code/figure_polycomb.py
echo "== F2 consumers: scripts reading genomewide_plots"
grep -rln "genomewide_plots" --include=*.py --include=*.R --include=*.r --include=*.sh $R | grep -v reviews/opus_audit
echo "== quotes of the swapped per-date H3K27me3 labels (+0.374)"
grep -rn "0\.374, +0\.164\|+0.374" --include=*.md $R | grep -v reviews/opus_audit | cut -c1-200
echo "end $(date -u +%FT%TZ)"
