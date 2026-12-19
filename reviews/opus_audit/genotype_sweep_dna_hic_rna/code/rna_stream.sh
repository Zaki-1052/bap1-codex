#!/usr/bin/env bash
# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/rna_stream.sh
# Stream each RNA library's FASTQ mates through a fixed-string grep for Bap1 exon and
# junction 25-mers and keep only the matching sequence lines (one line per matching read).
# P11/P12 libraries are streamed from the public SRA original-file bucket (URLs, sizes in
# results/rna_stream_inputs.tsv); adult libraries are read from the lab's local FASTQs.
# Downloads are checked against the expected byte counts; zcat/grep exit codes are checked
# under pipefail (grep exit 1 = no match is accepted, >1 is an error).
# Usage: rna_stream.sh INPUTS.tsv PATTERNS OUTDIR [name ...]   (names restrict the libraries)
set -uo pipefail
inputs=$1; patterns=$2; outdir=$3; shift 3
mkdir -p "$outdir"
export LC_ALL=C

run_mate() {   # name mate source path expected_size
  local name=$1 mate=$2 src=$3 path=$4 size=$5
  local out="$outdir/${name}_${mate}.hits.txt" tmp="$outdir/${name}_${mate}.hits.tmp" stat="$outdir/${name}_${mate}.status"
  local t0; t0=$(date -u +%FT%TZ)
  if [[ $src == s3 || $src == ena ]]; then
    local got="$outdir/${name}_${mate}.bytes"
    curl --fail --silent --show-error --location --retry 4 --connect-timeout 30 --max-time 7200 \
         -w '%{size_download}\n' -o >(zcat | grep -F -f "$patterns" > "$tmp"; echo "zcat_grep ${PIPESTATUS[*]}" > "$stat.pipe") \
         "$path" > "$got"
    local cs=$?
    # wait for the process substitution to finish writing its status
    for i in $(seq 1 600); do [[ -s "$stat.pipe" ]] && break; sleep 1; done
    local n; n=$(cat "$got")
    echo -e "$name\t$mate\t$src\tcurl_exit=$cs\tbytes=$n\texpected=$size\t$(cat "$stat.pipe")\tstart=$t0\tend=$(date -u +%FT%TZ)" > "$stat"
    if [[ $cs -ne 0 || "$n" != "$size" ]]; then echo "FAIL download $name $mate" >> "$stat"; return 1; fi
  else
    zcat "$path" | grep -F -f "$patterns" > "$tmp"
    local ps=("${PIPESTATUS[@]}")
    echo -e "$name\t$mate\t$src\tzcat_exit=${ps[0]}\tgrep_exit=${ps[1]}\tbytes=$(stat -c %s "$path")\tstart=$t0\tend=$(date -u +%FT%TZ)" > "$stat"
    if [[ ${ps[0]} -ne 0 || ${ps[1]} -gt 1 ]]; then echo "FAIL $name $mate" >> "$stat"; return 1; fi
  fi
  mv "$tmp" "$out"
}

tail -n +2 "$inputs" | while IFS=$'\t' read -r name acc stage cond src r1 r2 s1 s2 pairs; do
  if [[ $# -gt 0 ]]; then
    keep=0; for want in "$@"; do [[ $want == "$name" ]] && keep=1; done
    [[ $keep -eq 1 ]] || continue
  fi
  if [[ -s "$outdir/${name}_1.hits.txt" && -s "$outdir/${name}_2.hits.txt" ]]; then
    echo "$(date -u +%FT%TZ) skip $name (done)"; continue
  fi
  echo "$(date -u +%FT%TZ) start $name ($src)"
  run_mate "$name" 1 "$src" "$r1" "$s1" &
  p1=$!
  run_mate "$name" 2 "$src" "$r2" "$s2" &
  p2=$!
  wait $p1; e1=$?; wait $p2; e2=$?
  echo "$(date -u +%FT%TZ) done $name exit $e1 $e2"
  cat "$outdir/${name}_1.status" "$outdir/${name}_2.status"
done
echo "$(date -u +%FT%TZ) all done"
