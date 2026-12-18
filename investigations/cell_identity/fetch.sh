#!/bin/bash
# investigations/cell_identity/fetch.sh
set -eou pipefail
cd "$WORK/downloads/cell_identity"
date -u
name=GSE165371_cb_adult_mouse.tar.gz
curl --version
curl --retry 3 --fail --location --show-error --silent --continue-at - -o "$name" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165371/suppl/$name"
sha256sum "$name"
tar tvzf "$name"
date -u
