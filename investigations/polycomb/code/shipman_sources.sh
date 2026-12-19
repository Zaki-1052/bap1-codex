#!/usr/bin/env bash
# investigations/polycomb/code/shipman_sources.sh
# Public antibody catalogue, IP metrics and normalized MS table. No lab data transferred.
set -euo pipefail
mkdir -p "$PCWORK/assay_controls"
cd "$PCWORK/assay_controls"
for i in 3 4 6; do
    name="13059_2024_3415_MOESM${i}_ESM.xlsx"
    url="https://pmc-oa-opendata.s3.amazonaws.com/PMC11465688.1/$name"
    echo "$url"
    curl --connect-timeout 20 --max-time 80 --fail --silent --show-error --location --retry 3 "$url" -o "$name"
    sha256sum "$name"
done
