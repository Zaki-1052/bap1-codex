#!/usr/bin/env bash
# investigations/polycomb/code/conway_figures.sh
# Reference panel labels, perturbation identities and controls in PMC8428331.
set -euo pipefail
cd "$PCWORK/conway"
for file in gr1.jpg gr4.jpg gr5.jpg mmc1.pdf; do
    url="https://pmc-oa-opendata.s3.amazonaws.com/PMC8428331.1/$file"
    echo "$url"
    if ! test -f "$file"; then
        curl --fail --silent --show-error --location --connect-timeout 30 --max-time 240 --retry 3 "$url" -o "$file.inprogress"
        mv "$file.inprogress" "$file"
    fi
    sha256sum "$file"
    file "$file"
done
pdftotext -layout mmc1.pdf supplement.txt
grep -i -n -E 'AEBP|PCL|H3K36me2|TCF|E14' supplement.txt | cut -c1-180 | head -50
