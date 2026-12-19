#!/usr/bin/env bash
# investigations/polycomb/code/matlik_geo.sh
set -euo pipefail
cd "$PCWORK/ramesh"
for key in GSE223487 GSE223485 GSE223486; do
  for object in self gsm; do
    if [[ $key == GSE223487 && $object == gsm ]]; then continue; fi
    url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$key&targ=$object&form=text&view=full"
    echo "$url"
    curl --fail --silent --show-error --location --retry 3 "$url" -o "${key}_$object.txt"
    sha256sum "${key}_$object.txt"
    grep -E '^!(Series_title|Series_summary|Series_supplementary_file|Sample_title|Sample_supplementary_file) =' "${key}_$object.txt" |head -14 || true
    sleep 1
  done
done
