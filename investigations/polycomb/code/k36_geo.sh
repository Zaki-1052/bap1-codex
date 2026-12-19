#!/usr/bin/env bash
# investigations/polycomb/code/k36_geo.sh
set -euo pipefail
mkdir -p "$PCWORK/specificity"
cd "$PCWORK/specificity"
for key in "$@"; do
  for target in self gsm; do
    url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$key&targ=$target&form=text&view=full"
    file="${key}_$target.txt"
    echo "$url"
    curl --connect-timeout 20 --max-time 120 --fail --silent --show-error --location --retry 3 "$url" -o "$file"
    sha256sum "$file"
    grep -E '^!(Series_title|Series_pubmed_id|Sample_title) =' "$file" |cut -c1-145
  done
done
