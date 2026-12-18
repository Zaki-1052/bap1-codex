#!/usr/bin/env bash
# research/environments/bootstrap.sh
set -euo pipefail
source "$(dirname "$0")/../code/activate.sh"
date -u
"$PY" -m pip install --only-binary=:all: "numpy<2.4" "pandas<3" scipy openpyxl pyarrow matplotlib seaborn statsmodels scikit-learn pyBigWig pysam pyfaidx bioframe polars pypdf pymupdf fastcluster h5py threadpoolctl
"$PY" -m pip freeze > "$RESEARCH/environments/astra-initial.txt"
date -u
