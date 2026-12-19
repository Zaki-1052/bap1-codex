#!/usr/bin/env bash
# investigations/polycomb/code/parmar_sources.sh
# Published wild-type developmental H3K27me1 cohort. Preserve the submitted run metadata.
set -euo pipefail
mkdir -p "$PCWORK/parmar"
cd "$PCWORK/parmar"
function fetch_public_record {
    local out=$1 url=$2
    echo "$url"
    if [[ ! -e $out ]]; then
        curl --fail --silent --show-error --location --retry 3 --connect-timeout 30 --max-time 300 "$url" -o "$out.inprogress"
        mv "$out.inprogress" "$out"
    fi
    sha256sum "$out"
}
fetch_public_record ena.tsv 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1150596&result=read_run&fields=run_accession,sample_accession,experiment_title,fastq_ftp,fastq_bytes,fastq_md5,read_count,base_count&format=tsv'
head -2 ena.tsv
wc -l ena.tsv
grep -i 'me1' ena.tsv | cut -f1-3 || true
fetch_public_record analysis.tsv 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1150596&result=analysis&fields=analysis_accession,analysis_title,submitted_ftp&format=tsv'
head -5 analysis.tsv
wc -l analysis.tsv
for db in sra biosample; do
    if [[ $db == sra ]]; then col=1; else col=2; fi
    ids=$(tail -n+2 ena.tsv | cut -f "$col" | sort -u | paste -s -d,)
    fetch_public_record "$db.xml" "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=$db&id=$ids&retmode=xml"
done
