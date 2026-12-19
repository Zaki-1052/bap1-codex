#!/usr/bin/env bash
# investigations/polycomb/code/candidate_ko.sh
# Public technical comparator screen. No local data sent.
set -euo pipefail
base="$PCWORK/assay_controls"
mkdir -p "$base"
cd "$base"
for id in GSM5599911 GSM3772686 GSM7791151; do
  url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$id&targ=self&form=text&view=full"
  echo "$url"
  curl --connect-timeout 20 --max-time 75 --fail --silent --show-error --location --retry 3 "$url" -o "$id.txt"
  sha256sum "$id.txt"
  grep -E '^!(Sample_title|Sample_supplementary_file|Sample_series_id|Sample_characteristics_ch1 = chip antibody)' "$id.txt"
done
