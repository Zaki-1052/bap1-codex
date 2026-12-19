#!/usr/bin/env bash
# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/code/rna_bam_depth.sh
# Verifier's samtools recount of Bap1 exon depth in the 14 adult STAR BAMs (independent of
# Astra's bap1_exon_junctions.py and the auditor's k-mers). Exons from GENCODE vM10
# ENSMUST00000022458 (1-based closed in GTF; converted to BED 0-based half-open here).
# bedcov -Q 255 (STAR unique), -j (do not count deletions/ref skips, i.e. introns of spliced reads).
# Output: per library summed base depth over exons 6-12 ("floxed") and exons 1-5,13-17 ("other").
set -euo pipefail
SAM=/data2/codex/work/environments/mariner_env/bin/samtools
out=$1
bed=$(mktemp -p /data2/codex/work/scratch/opus_audit/genotype_sweep_dna_hic_rna_verify bap1_exons.XXXX.bed)
awk -F'\t' '$3=="exon" && $9 ~ /ENSMUST00000022458/ { match($9,/exon_number [0-9]+/); n=substr($9,RSTART+12,RLENGTH-12)+0;   # +0: numeric, not string comparison (first run failed on this)
  set=(n>=6 && n<=12)?"floxed":"other"; printf "%s\t%d\t%d\t%s\t%s\n", $1, $4-1, $5, n, set }' \
  /data2/rs_256/rnaseq/mouse/gencode.vM10.annotation.gtf > "$bed"
echo -e "library\tfloxed_bases\tother_bases\tfloxed_len\tother_len" > "$out"
for l in Ctrl1 Ctrl2 Ctrl3 Ctrl4 Ctrl5 Ctrl6 Ctrl7 Mut1 Mut2 Mut3 Mut4 Mut5 Mut6 Mut7; do
  b=/data2/rs_256/rnaseq/mouse/aligned/RNAseqLate${l}_Aligned.sortedByCoord.out.bam
  "$SAM" bedcov -Q 255 -j "$bed" "$b" | awk -F'\t' -v l=RNAseqLate$l '{ s[$5]+=$6; L[$5]+=$3-$2 }
    END { printf "%s\t%d\t%d\t%d\t%d\n", l, s["floxed"], s["other"], L["floxed"], L["other"] }' >> "$out"
done
