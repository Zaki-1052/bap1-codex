#!/bin/bash
# research/reviews/opus_audit/code_main/code/tlen_and_overlay_checks.sh
# (a) read-1 TLEN sign counts in one P12 lab BAM (chr1-3): shows -f 66 + TLEN>0 keeps half the pairs.
# (b) fraction of DiffBind overlay fragments that fall in unreadable bins (crosstab_counts.tsv).
set -euo pipefail
S=/data2/codex/work/environments/mariner_env/bin/samtools
B=/data2/rs_256/workdir/aligned.aug10/sorted/P12/index_28_early_mut_4_H2AK119ub_S46_L001_aligned_reads.bam
echo "# (a) $B chr1-3"
$S view -@2 -f 66 $B chr1 chr2 chr3 | awk -F'\t' '{if($9>0)p++; else if($9<0)n++; else z++} END{print "read1 tlen>0",p,"tlen<0",n,"tlen==0",z+0}'
echo "# (b) overlay fragments in unreadable bins"
/data2/codex/work/environments/astra/bin/python -c "
import pandas as pd
c=pd.read_csv('/data2/codex/research/investigations/ub_composition/results/crosstab_counts.tsv',sep='\t')
g=c[c.ovl.isin(['up','down'])].groupby(['ovl','genotype','cls']).n.sum().unstack('cls')
print((g['unreadable']/g.sum(axis=1)).round(4).to_string())
"
