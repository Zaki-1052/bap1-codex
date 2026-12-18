#!/bin/bash
# investigations/cell_identity/later.sh
set -euo pipefail
bash run.sh robustness flanks ambient figures tracks low_counts sorted_chromatin
"$PY" zhao.py SRR39685811 SRR39685816 SRR39685817 > logs/zhao.log 2>&1
