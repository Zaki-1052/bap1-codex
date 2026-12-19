#!/usr/bin/env bash
# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/code/evoc_recount.sh
# Verifier's independent recount of evoC Bap1 core and flank coverage with the tabix CLI and awk
# (no pysam, no auditor code). Per-CpG rows are written so the core can be inspected CpG by CpG.
# Windows in 1-based closed coordinates (auditor's 0-based half-open converted):
#   core   14:31254033-31256791
#   flank  14:31243401-31253400 and 14:31257401-31267400
# Column 2 (Start) is the 1-based C of the CpG; column 7 is num_total.
set -euo pipefail
TABIX=/data2/codex/work/environments/mariner_env/bin/tabix
out=$1
echo -e "stage\tlibrary\twindow\tpos\tnum_total" > "$out"
for d in /data2/codex/repos/quant_CG_adult /data2/codex/repos/bigwig/quant_CG; do
  stage=adult; [[ $d == *bigwig* ]] && stage=P12
  for f in "$d"/evoC-Bap1-*.genome.modc_quant.tsv.gz; do
    lib=$(basename "$f" .genome.modc_quant.tsv.gz)
    "$TABIX" "$f" 14:31243401-31267400 | awk -v s="$stage" -v l="$lib" 'BEGIN{OFS="\t"}
      { p=$2; w="";
        if (p>=31254033 && p<=31256791) w="core";
        else if ((p>=31243401 && p<=31253400) || (p>=31257401 && p<=31267400)) w="flank";
        if (w!="") print s,l,w,p,$7 }' >> "$out"
  done
done
