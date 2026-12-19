#!/bin/bash
# research/reviews/opus_audit/upstream/verify/code/consumers.sh
# Which research scripts read Opus's half-pair parquets (work/retained/opus/fragments/), directly or via outputs?
R=/data2/codex/research
echo "== direct readers in investigations/ and code/"
grep -rn --include=*.py -E "retained/opus/fragments([^_]|$)" $R/investigations $R/code || true
echo "== readers of temporal_order outputs"
grep -rln --include=*.py -E "peak_counts.tsv|element_effects.tsv|libraries.tsv" $R/investigations/temporal_order/code || true
echo "== summit_profiles library filter"
grep -n "L = L\[" $R/investigations/temporal_order/code/summit_profiles.py
echo "== readers of compartment/ outputs"
grep -rn --include=*.py -E "compartment/(counts_|unit_effects|summary|matched)" $R/investigations || true
grep -n "mc = mc\[" $R/investigations/ub_composition/code/figure_main.py
