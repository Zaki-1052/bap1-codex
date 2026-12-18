# investigations/architecture/code/granule.sh
set -euo pipefail
source research/investigations/architecture/code/start.sh
for f in GSE95599_Methylation_Hydroxymethylation_GC_MellenM_genes.txt.gz GSE95583_Nuclear_RNA_GC_MellenM_genes.bed.txt.gz; do
    base="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE95nnn/${f%%_*}"
    curl -fsSL "$base/suppl/$f" >"$W/$f"
    curl -fsSL "$base/soft/${f%%_*}_family.soft.gz" >"$W/${f%%_*}.soft.gz"
    sha256sum "$W/$f" "$W/${f%%_*}.soft.gz"
done
other=GSE138822_chd4DhsDiffBindDeSeq2ReportAll.txt.gz
curl -fsSL "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138822/suppl/$other" -o "$W/$other"
sha256sum "$W/$other"
