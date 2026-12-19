#!/usr/bin/env bash
# investigations/polycomb/code/shipman_sra.sh
# Inspect public original and archive distribution routes to quantify the same named runs.
set -euo pipefail
list="$PC/results/shipman_read_sources.tsv"
ids=$(awk -F'\t' 'NR>1{print $8}' "$list" |sort|paste -s -d,)
url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=$ids&retmode=xml"
f="$PCWORK/assay_controls/shipman_sra.xml"
echo "$url"
curl --fail --silent --show-error --location --connect-timeout 20 --retry 3 --max-time 120 "$url" -o "$f"
sha256sum "$f"
"$PY" - "$f" <<'PY'
from xml.etree import ElementTree
import sys
for r in ElementTree.parse(sys.argv[1]).iter("RUN"):
 print(r.attrib['accession'],r.attrib.get('total_spots'))
 for entry in r.iter("SRAFile"):print(entry.get('supertype'),entry.get('size'),entry.get('url'))
PY
