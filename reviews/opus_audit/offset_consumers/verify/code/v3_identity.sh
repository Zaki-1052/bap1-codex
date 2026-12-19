#!/bin/bash
# research/reviews/opus_audit/offset_consumers/verify/code/v3_identity.sh
# Byte-compare the Hi-C reference H2AK119ub pair with the numbered plotting tracks (OC-Q2 provenance),
# and show the collection dates of the two numbered libraries (from v1_totals.tsv).
set -u
date -u +%FT%TZ
cmp /data2/rs_256/hic/ref_bigwigs/H2AK119ubCtrl.bw /data/rs_256/genomewide_plots/H2AK119ubCtrl4.bw && echo "ref H2AK119ubCtrl.bw == genomewide_plots H2AK119ubCtrl4.bw (identical)"
cmp /data2/rs_256/hic/ref_bigwigs/H2AK119ubMut.bw /data/rs_256/genomewide_plots/H2AK119ubMut2.bw && echo "ref H2AK119ubMut.bw == genomewide_plots H2AK119ubMut2.bw (identical)"
cmp /data2/rs_256/hic/ref_bigwigs/H2AK119ubCtrl.bw /data2/codex/repos/sdsc/bigwigs/H2AK119ubCtrl.bw && echo "ref Ctrl == sdsc Ctrl (identical)"
cmp /data2/rs_256/hic/ref_bigwigs/H2AK119ubMut.bw /data2/codex/repos/sdsc/bigwigs/H2AK119ubMut.bw && echo "ref Mut == sdsc Mut (identical)"
grep -E "ub_(ctrl|mut)_all_(4|2)\b" "$(dirname "$0")/../results/v1_totals.tsv" | cut -f1,5,6,8
grep -n "legacy tables\|aren't used" /data2/rs_256/hic/cool/paper/Figure1_domain_remodeling/Figure1_compute.ipynb
ls /data2/rs_256/hic/cool/paper/Figure1_domain_remodeling/results/ | grep -c f1_correlations || true
date -u +%FT%TZ
