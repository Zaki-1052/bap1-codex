#!/bin/bash
# research/reviews/opus_audit/offset_consumers/verify/code/v8_provenance.sh
# Provenance checks behind the Q2/Q4/Q5 verdicts and the inventory spot checks (read-only greps).
set -u
PY=/data2/codex/work/environments/astra/bin/python
PAPER=/data2/rs_256/hic/cool/paper
EM=/data2/codex/repos/early-modality
echo "== start $(date -u +%FT%TZ)"
echo "== Q2: every file in the Hi-C paper tree that reads TAD mark signal or the f1 correlation/TAD tables"
grep -rIl -E "TAD_signal_modifications|spannorm|_span_delta|_anchor_delta|f1_correlations|f1_tad_pc1" "$PAPER" 2>/dev/null
echo "-- lines naming *_delta / f1_correlations outside fig1_compartment_tad.py and tad_signal.py:"
grep -rIn -E "_span_delta|_anchor_delta|f1_correlations" "$PAPER" 2>/dev/null | grep -v -E "fig1_compartment_tad.py|reference/tads/tad_signal.py" | cut -c1-300
echo "== Q4: statements about H2AK119ub / H3K36me3 / MeCP2 at escapers in walkthroughs and docs"
for f in "$EM/html/escaper_go_walkthrough.html" "$EM/escaper_go_walkthrough.html" "$EM/docs/histones-cpgs.md"; do
  echo "-- $f"
  $PY - "$f" <<'PYEOF'
import re, html, sys
t = open(sys.argv[1], errors="ignore").read()
t = re.sub(r"<script.*?</script>|<style.*?</style>", "", t, flags=re.S)
t = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", t)))
for m in re.finditer(r"H2AK119ub|K119ub|H3K36me3|MeCP2", t):
    print("   ...", t[max(0, m.start()-160):m.start()+160])
PYEOF
done
echo "-- section 96 marks_to_plot:"
grep -n -A2 "marks_to_plot <-" "$EM/viz_sections/section_96_escaper_histone_vs_rna.R"
echo "== Q5: where 0.406 and the 822/2,020 counts are stated"
grep -rn "0\.406" /data2/codex/research/FINDINGS.md /data2/codex/research/investigations/regulatory_dna/geography.md /data2/codex/research/README.md /data2/codex/research/OPUS_REPORT.md 2>/dev/null | cut -c1-220
grep -n "822 KR" /data2/codex/research/investigations/regulatory_dna/geography.md | cut -c1-160
echo "== Inventory: consumers.tsv class counts"
$PY -c "import pandas as pd; c=pd.read_csv('/data2/codex/research/reviews/opus_audit/offset_consumers/consumers.tsv',sep='\t'); print(len(c)); print(c.classification.value_counts().to_string())"
echo "== Inventory spot checks (cited lines)"
R=/data2/codex/repos/mariner_hi-c
echo "-- C09"; sed -n 172,178p $R/biomodal/downstream/scripts/preprocess_k119ub_bigwig.R
echo "-- C24"; sed -n 165,171p $R/loops/scripts/preprocess_k119ub_anchor_signal.R
echo "-- C23"; sed -n 170,182p $R/abc/scripts/preprocess_k119ub_enhancer_signal.R
echo "-- C21"; sed -n 133,134p $EM/scripts/k119ub_p12_limma.R
echo "-- C30"; sed -n 45,49p $PAPER/Supplementary/S4_stripenn/scripts/04b_delta_mark_violins_bigwig.py
echo "-- C49"; sed -n 146,148p /data2/codex/research/investigations/development/code/external_contrasts.py
echo "-- C51"; sed -n 67,70p /data2/codex/research/investigations/long_genes/evidence.py
echo "-- C58"; sed -n 42,44p /data2/codex/research/investigations/progression/switching.py
echo "-- anchor_span_signal readers under research/ (excluding this audit):"
grep -rIl "anchor_span_signal" /data2/codex/research 2>/dev/null | grep -v "reviews/opus_audit/offset_consumers"
echo "== end $(date -u +%FT%TZ)"
