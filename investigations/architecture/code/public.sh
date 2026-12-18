# investigations/architecture/code/public.sh
set -euo pipefail
source research/investigations/architecture/code/start.sh
base=https://raw.githubusercontent.com/tanlongzhi/dip-c/289c1a4bc0f2fe845b524716d74ff058fa4676e6
for f in color/mm10.cpg.1m.txt scripts/cpg.sh README.md color2.py scripts/hickit_pairs_to_con.sh; do
    curl -fsSL "$base/$f" > "$W/${f##*/}"
done
curl -fLsS https://pmc-oa-opendata.s3.amazonaws.com/PMC11059189.1/NIHMS1985639-supplement-Supplementary_Materials.docx > "$W/methods.docx"
sha256sum "$W"/{mm10.cpg.1m.txt,cpg.sh,README.md,color2.py,hickit_pairs_to_con.sh,methods.docx} "$D"/{GSE246785_mouse.cpg_b1m.color2.tar.gz,NIHMS1985639-supplement-Table_S4.xlsx}
