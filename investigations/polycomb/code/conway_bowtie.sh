#!/usr/bin/env bash
# investigations/polycomb/code/conway_bowtie.sh
# Confirm SAM flags, template lengths and names with both species' small indices.
set -euo pipefail
folder="$TMPDIR/conway/pilot"
mkdir -p "$folder"
cd "$folder"
for m in 1 2; do
    head -n 20000 "$TMPDIR/conway/SRR13204623/selected$m.fq" > "mate$m.fq"
    [[ $(wc -l < "mate$m.fq") == 20000 ]]
    sha256sum "mate$m.fq"
done
d="$PCWORK/conway"
for species in fly mouse; do
    case "$species" in
        fly) ref="$d/dm6" ;;
        mouse) ref="${MM10_INDEX:-/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10}" ;;
    esac
    "$d/tools/bowtie-inspect-s" -s "$ref" > "$species.ref"
    head -7 "$species.ref"
    "$d/tools/bowtie-align-s" --chunkmbs 1024 -m 1 --best -S --no-unal -q -I 10 -X 1000 -p 1 --seed 1 "$ref" -1 mate1.fq -2 mate2.fq > "$species.sam"
    sha256sum "$species.sam"
    awk 'substr($0,1,1)!="@"{n++; if(n<=8)print $1,$2,$3,$4,$5,$6,$7,$8,$9}END{print "records",n}' "$species.sam"
done
