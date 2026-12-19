#!/usr/bin/env bash
# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/code/em_recount.sh
# Verifier's awk recount of deep EM-seq Bap1 core and flank CH coverage from the lab feature
# tables (repos/emseq-repo/results/02b_features/<pool>_feature_mch.tsv). Same windows as the
# auditor, rebuilt from the table: Exon/Intron rows (deduplicated on start,end) wholly inside
# [31254032, 31256791) = core; wholly inside [31251449, 31253575) or [31257289, 31259944] = flank.
# Prints per-pool sums and retention (controls: leave-one-out pooled controls; mutants: all controls).
set -euo pipefail
D=/data2/codex/repos/emseq-repo/results/02b_features
for p in ctrl_M1 ctrl_M2 ctrl_F1 ctrl_F2 mut_M1 mut_M2 mut_F1 mut_F2; do
  awk -F'\t' -v p="$p" '$2=="Bap1" && ($3=="Exon"||$3=="Intron") { k=$6":"$7; if (k in seen) next; seen[k]=1;
      s=$6; e=$7; w="";
      if (s>=31254032 && e<=31256791) w="core";
      else if ((s>=31251449 && e<=31253575) || (s>=31257289 && e<=31259944)) w="flank";
      if (w!="") { sum[w]+=$11; n[w]++ } }
      END { printf "%s\t%d\t%d\t%d\t%d\n", p, sum["core"], sum["flank"], n["core"], n["flank"] }' "$D/${p}_feature_mch.tsv"
done | awk -F'\t' 'BEGIN{OFS="\t"; print "pool","core","flank","core_rows","flank_rows","retention"}
  { pool[NR]=$1; c[NR]=$2; f[NR]=$3; nc[NR]=$4; nf[NR]=$5; if ($1 ~ /^ctrl/) { C+=$2; F+=$3 } }
  END { for (i=1;i<=NR;i++) { rc=C; rf=F; if (pool[i] ~ /^ctrl/) { rc-=c[i]; rf-=f[i] }
          printf "%s\t%d\t%d\t%d\t%d\t%.4f\n", pool[i], c[i], f[i], nc[i], nf[i], (c[i]/f[i])/(rc/rf) } }'
