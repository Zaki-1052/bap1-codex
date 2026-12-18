#!/usr/bin/env bash
# investigations/noncg/code/install_edge_original.sh
# Place historical packages exclusively in this investigation's isolated R library.
set -euo pipefail
source "$(dirname "$0")/setup.sh"
mkdir -p "$RAW/rlib" "$RAW/src"
R_LIBS_USER="$RAW/rlib:$R_LIBS_USER"
export R_LIBS_USER MAKEFLAGS=-j1
cd "$TMPDIR"
for name in limma_3.58.1 edgeR_4.0.16; do
  url="https://bioconductor.org/packages/3.18/bioc/src/contrib/${name}.tar.gz"
  echo "$url"
  path="$RAW/src/${name}.tar.gz"
  curl -fsSL --retry 2 "$url" --output "$path"
  sha256sum "$path"
  "$MARINER/bin/R" CMD INSTALL --library="$RAW/rlib" "$path"
done
"$MARINER/bin/Rscript" --vanilla -e 'library(edgeR);print(find.package(c("limma","edgeR"))); print(sessionInfo());print(edgeR:::glmQLFit.DGEList)'
