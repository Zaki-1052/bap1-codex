#!/usr/bin/env bash
# investigations/polycomb/code/get_ramirez.sh
set -euo pipefail
dst="$PCWORK/ramirez"
mkdir -p "$dst"
cd "$dst"
for n in 8 9 10 11; do
    name="12864_2023_9368_MOESM${n}_ESM.txt"
    url="https://pmc-oa-opendata.s3.amazonaws.com/PMC10291752.1/$name"
    echo "$url"
    if [[ ! -e $name ]]; then
        curl --fail --silent --show-error --location --retry 3 "$url" -o "$name.part"
        mv "$name.part" "$name"
    fi
    sha256sum "$name"
done
