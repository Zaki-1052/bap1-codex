#!/usr/bin/env bash
# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/code/evoc_atoh1.sh
# Verifier: evoC Cre marker = mean num_total per covered CpG row in the lab's Atoh1 window
# (1-based 6:64,725,001-64,735,000) divided by the same over 1 Mb on each side
# (6:63,725,001-64,725,000 and 6:64,735,001-65,735,000). Per-row mean, not sum per bp
# (auditor used its own normalisation; compare ordering and separation, not exact values).
set -euo pipefail
TABIX=/data2/codex/work/environments/mariner_env/bin/tabix
echo -e "stage\tlibrary\tatoh1_mean\tbg_mean\tratio"
for d in /data2/codex/repos/quant_CG_adult /data2/codex/repos/bigwig/quant_CG; do
  stage=adult; [[ $d == *bigwig* ]] && stage=P12
  for f in "$d"/evoC-Bap1-*.genome.modc_quant.tsv.gz; do
    lib=$(basename "$f" .genome.modc_quant.tsv.gz)
    "$TABIX" "$f" 6:63725001-65735000 | awk -v s=$stage -v l=$lib '
      { if ($2>=64725001 && $2<=64735000) { a+=$7; na++ } else { b+=$7; nb++ } }
      END { printf "%s\t%s\t%.3f\t%.3f\t%.3f\n", s, l, a/na, b/nb, (a/na)/(b/nb) }'
  done
done
