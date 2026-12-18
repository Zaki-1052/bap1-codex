#!/usr/bin/env bash
# investigations/noncg/code/get_marker.sh
# Public Cre marker sequence for in silico attribution of endogenous reads.
set -euo pipefail
source "$(dirname "$0")/setup.sh"
mkdir -p "$RAW/src"
url='https://www.ebi.ac.uk/ena/browser/api/fasta/X03453.1'
echo "$url"
path="$RAW/src/X03453.1.fa"
curl -fsSL --retry 2 "$url" -o "$path"
head -n 1 "$path"
sha256sum "$path"
