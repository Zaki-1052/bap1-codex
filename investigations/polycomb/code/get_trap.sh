#!/usr/bin/env bash
# investigations/polycomb/code/get_trap.sh
set -euo pipefail
cd "$PCWORK/specificity"
src="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223486/suppl/GSE223486_RNAseq_counts.csv.gz"
file="${src##*/}"
echo "$src"
curl --fail --silent --show-error --location --retry 3 --max-time 120 "$src" -o "$file"
gzip -t "$file"
sha256sum "$file"
gzip -dc "$file" |sed -n '1,3p'|cut -c1-410
