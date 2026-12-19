#!/usr/bin/env bash
# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/rna_sra_stream.sh
# For the two P11/P12 mutants without original-file URLs (SRR37101590 = RNAseqEarlyMut4,
# SRR37101592 = RNAseqEarlyMut2; Astra also used SRA archive conversion for these): download
# the SRA ODP archive (byte count checked against the S3 Content-Length), then stream both
# mates through fastq-dump (te_analysis env, read-only via conda run) into the same Bap1
# k-mer grep as rna_stream.sh. Output lines are read sequences; mates are kept in one file
# per run (_1 = all reads; _2 left empty) because fastq-dump --stdout interleaves them.
# The archive is scratch and can be deleted after the hits are verified.
set -uo pipefail
patterns=$1; outdir=$2; sradir=$3; shift 3
export LC_ALL=C
for pair in "$@"; do
  name=${pair%%:*}; acc=${pair##*:}
  url="https://sra-pub-run-odp.s3.amazonaws.com/sra/$acc/$acc"
  want=$(curl -sI "$url" | awk 'tolower($1)=="content-length:"{print $2}' | tr -d '\r')
  echo "$(date -u +%FT%TZ) $name $acc expected bytes $want"
  if [[ ! -s "$sradir/$acc.sra" || $(stat -c %s "$sradir/$acc.sra") != "$want" ]]; then
    curl --fail --silent --show-error --location --retry 5 --retry-all-errors --continue-at - \
         --connect-timeout 30 --max-time 7200 -o "$sradir/$acc.sra" "$url"
    echo "curl exit $?"
  fi
  got=$(stat -c %s "$sradir/$acc.sra")
  if [[ "$got" != "$want" ]]; then echo "FAIL size $got != $want"; continue; fi
  tmp="$outdir/${name}_1.hits.tmp"
  conda run --no-capture-output --prefix /home/ubuntu/miniconda3/envs/te_analysis fastq-dump --stdout --split-spot --skip-technical \
      "$sradir/$acc.sra" | grep -F -f "$patterns" > "$tmp"
  ps=("${PIPESTATUS[@]}")
  nspots=$(conda run --no-capture-output --prefix /home/ubuntu/miniconda3/envs/te_analysis sra-stat --quick "$sradir/$acc.sra" 2>/dev/null | head -1)
  echo -e "$name\t$acc\tsra\tfastq_dump_exit=${ps[0]}\tgrep_exit=${ps[1]}\tsra_bytes=$got\tsra_stat=$nspots\tend=$(date -u +%FT%TZ)" | tee "$outdir/${name}_1.status"
  if [[ ${ps[0]} -ne 0 || ${ps[1]} -gt 1 ]]; then echo "FAIL $name"; continue; fi
  mv "$tmp" "$outdir/${name}_1.hits.txt"
  : > "$outdir/${name}_2.hits.txt"
  echo -e "$name\t2\tsra\tinterleaved_in_mate1_file" > "$outdir/${name}_2.status"
done
echo "$(date -u +%FT%TZ) all done"
