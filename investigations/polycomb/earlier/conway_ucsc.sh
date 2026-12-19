#!/usr/bin/env bash
# investigations/polycomb/code/conway_sources.sh
# Freeze source XML and map public assay labels to the normalized archives.
set -euo pipefail
cd "$PCWORK/conway"
fetch_record(){
  local out="$1" url="$2"
  echo "$url"
  if [[ ! -f $out ]]; then
    curl --silent --show-error --fail --location --retry 4 --connect-timeout 30 --max-time 180 "$url" -o "$out.inprogress"
    mv "$out.inprogress" "$out"
  fi
  sha256sum "$out"
}
ids=$(awk -F '\t' 'NR>1 {print $9}' "$PC/results/conway_sources.tsv" | paste -s -d,)
fetch_record 'sra.xml' "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=$ids&retmode=xml"
fetch_record 'dm6_md5sum.txt' 'https://hgdownload.soe.ucsc.edu/goldenPath/dm6/bigZips/md5sum.txt'
grep -E 'dm6.fa.gz$' dm6_md5sum.txt
