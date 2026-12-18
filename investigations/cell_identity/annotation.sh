#!/bin/bash
# investigations/cell_identity/annotation.sh
set -euo pipefail
cd "$WORK/downloads/cell_identity"
rev=142415c287605059dbe2c3d59ed4124310e966bc
curl -fsSL --retry 2 "https://raw.githubusercontent.com/MacoskoLab/cerebellum-atlas-analysis/$rev/data/cluster_metadata.csv" -o cluster_metadata.csv
sha256sum cluster_metadata.csv
head -5 cluster_metadata.csv
