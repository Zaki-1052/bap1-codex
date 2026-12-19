#!/bin/bash
# research/reviews/opus_audit/coverage_matrix/verify/count_diffbind_awk.sh
# Independent recount (awk, not pandas) of DiffBind result tables: data rows, FDR<0.05 calls,
# and calls split by sign of column 9 (Fold) . Works for headed and headerless dba.report exports
# (seqnames start end width strand Conc Conc_g1 Conc_g2 Fold p.value FDR [annotation...]).
# Also prints the header (or 'HEADERLESS') so the group order behind the Fold sign is visible.
# Read only. Usage: bash count_diffbind_awk.sh <list_of_files>
echo "[$(date -u '+%F %T') UTC] start"
while read -r f; do
  [ -f "$f" ] || { echo "MISSING	$f"; continue; }
  case "$(basename "$f")" in ._*) continue;; esac
  awk -F'\t' -v F="$f" '
    NR==1 && $1=="seqnames" {hdr=$7"|"$8; next}
    NR==1 {hdr="HEADERLESS"}
    { n++; if ($11+0 < 0.05) { s++; if ($9+0 > 0) u++; else d++ } }
    END { printf "COUNT\t%s\trows=%d\tsig=%d\tpos=%d\tnonpos=%d\tgroups=%s\n", F, n, s, u, d, hdr }' "$f"
done < "$1"
echo "[$(date -u '+%F %T') UTC] done"
