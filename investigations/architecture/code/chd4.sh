# investigations/architecture/code/chd4.sh
set -euo pipefail
source research/investigations/architecture/code/start.sh
curl -fsSL https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138822/soft/GSE138822_family.soft.gz > "$W/chd4.soft.gz"
curl -fsSL https://pmc-oa-opendata.s3.amazonaws.com/PMC7347877.1/PMC7347877.1.txt > "$W/chd4.txt"
sha256sum "$W"/chd4.{txt,soft.gz}
"$MARINER/bin/python" -u "$A/code/chd4.py"
