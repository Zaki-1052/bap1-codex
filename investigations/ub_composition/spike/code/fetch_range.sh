#!/bin/bash
# fetch_range.sh: download the first BYTES of a gzip FASTQ with resumable HTTP range requests,
# then keep exactly the first N complete 4-line records. Used for the ENA copy of SRR37101567,
# whose submitter files are absent from the SRA source bucket and whose HTTPS stream kept dropping.
# Usage: fetch_range.sh <url> <bytes> <N> <out_prefix>
set -u
url=$1; bytes=$2; N=$3; out=$4
C=/data2/codex/work/environments/mariner_env/bin/curl
part=$out.part.gz
: > "$part"
for try in $(seq 1 40); do
  have=$(stat -c %s "$part")
  [ "$have" -ge "$bytes" ] && break
  $C -sS -r "${have}-$((bytes-1))" "$url" >> "$part" 2>>"$out.curl.err" || sleep 3
done
echo "downloaded $(stat -c %s "$part") of $bytes bytes after $try tries"
# zcat reports an unexpected end of file on the truncated gzip; only the leading records are kept.
zcat "$part" 2>>"$out.zcat.err" | head -n $((4*N)) > "$out.fastq"
echo "lines $(wc -l < "$out.fastq")"
