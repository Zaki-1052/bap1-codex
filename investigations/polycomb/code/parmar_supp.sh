#!/usr/bin/env bash
# investigations/polycomb/code/parmar_supp.sh
set -euo pipefail
base='https://pmc-oa-opendata.s3.amazonaws.com/PMC12500107.1'
cd "$PCWORK/parmar"
for filename in pgen.1011843.s001.docx pgen.1011843.s002.xlsx pgen.1011843.s003.xlsx pgen.1011843.s004.tif; do
    echo "$base/$filename"
    if [[ ! -f "$filename" ]]; then
        curl --fail --retry 3 --connect-timeout 30 --max-time 300 --silent --show-error --location "$base/$filename" -o "$filename.inprogress"
        mv "$filename.inprogress" "$filename"
    fi
    sha256sum "$filename"
    file "$filename"
done
