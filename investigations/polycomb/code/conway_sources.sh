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
stem=GCF_000001215.4_Release_6_plus_ISO1_MT
base="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/$stem"
fetch_record "dm6_md5sum.txt" "$base/md5checksums.txt"
for suffix in assembly_report.txt genomic.fna.gz; do
    source="${stem}_${suffix}"
    fetch_record "$source" "$base/$source"
    awk -v target="./$source" '$2==target {print}' dm6_md5sum.txt | md5sum -c -
done
head -24 "${stem}_assembly_report.txt"
