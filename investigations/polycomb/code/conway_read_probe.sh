#!/usr/bin/env bash
# investigations/polycomb/code/conway_read_probe.sh
# Check representative archives from each GEO submission with a separate paired-end mapper.
set -euo pipefail
cd "$TMPDIR/conway"
mkdir -p pilot_second
for mate in 1 2; do
    f="SRR14552224/trim${mate}.fq"
    expected=$("$PY" - "$mate" <<'PY'
from conway_align import READ_DATA, json
import sys
print(json.loads((READ_DATA/'SRR14552224_trim.json').read_text())['trimmed'][int(sys.argv[1])-1])
PY
)
    printf '%s  %s\n' "$expected" "$f"|sha256sum -c -
    head -n 20000 "$f" > "pilot_second/mate${mate}.fq"
    [[ $(wc -l < "pilot_second/mate${mate}.fq") == 20000 ]]
done
for folder in pilot pilot_second; do
    cd "$TMPDIR/conway/$folder"
    sha256sum mate{1,2}.fq
    for species in fly mouse; do
        case $species in
            fly) ref="$PCWORK/conway/dm6" ;;
            mouse) ref="${MM10_INDEX:-/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10}" ;;
        esac
        if [[ $folder == pilot_second ]]; then
            "$PCWORK/conway/tools/bowtie-align-s" --chunkmbs 1024 -m 1 --best -S --no-unal -q -I 10 -X 1000 -p 1 --seed 1 "$ref" -1 mate1.fq -2 mate2.fq > "$species.sam"
        fi
        [[ -s "$species.sam" ]]
        "$MARINER/bin/bowtie2" -p 1 --very-sensitive -I 10 -X 1000 --seed 1 -x "$ref" -1 mate1.fq -2 mate2.fq > "$species.alt.sam"
        sha256sum "$species.sam" "$species.alt.sam"
    done
done
