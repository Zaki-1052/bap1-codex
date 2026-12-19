#!/usr/bin/env bash
# investigations/polycomb/code/get_metadata.sh
set -euo pipefail
cd "$PC/results"
M="$RESEARCH/investigations/rna/tables/public_bioproject_ena.tsv"
for db in sra biosample; do
    if [[ $db == sra ]]; then col=1; else col=2; fi
    ids=$(awk -F'\t' -v c=$col '$4~/H3K27me3_late/{print $c}' "$M" | sort | paste -s -d,)
    out="${db}_me3.xml"
    if [[ ! -e $out ]]; then
        url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=$db&id=$ids&retmode=xml"
        echo "$url"
        curl --fail --silent --show-error --location --retry 5 "$url" -o "$out"
    fi
    sha256sum "$out"
done
url='https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1418631&result=read_run&fields=run_accession,sample_accession,experiment_title,fastq_ftp,fastq_bytes,fastq_md5,read_count,base_count&format=tsv'
echo "$url"
if [[ ! -e ena_read_run.tsv ]]; then
    curl --fail --silent --show-error --location --retry 5 "$url" -o ena_read_run.tsv
fi
sha256sum ena_read_run.tsv
