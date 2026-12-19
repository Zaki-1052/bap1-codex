#!/usr/bin/env bash
# investigations/polycomb/code/get_ramesh.sh
set -euo pipefail
mkdir -p "$PCWORK/ramesh"
cd "$PCWORK/ramesh"
for i in 2 3; do
    name="elife-86273-supp$i.xlsx"
    url="https://pmc-oa-opendata.s3.amazonaws.com/PMC10181825.1/$name"
    echo "$url"
    if [[ ! -e $name ]]; then
        curl --fail --silent --show-error --location --retry 4 "$url" -o "$name"
    fi
    sha256sum "$name"
done
