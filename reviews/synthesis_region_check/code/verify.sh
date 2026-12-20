#!/usr/bin/env bash
# reviews/synthesis_region_check/code/verify.sh
set -euo pipefail
cd "$(dirname "$0")"/..
source ../../code/activate.sh
export TMPDIR="$WORK/scratch/synthesis_region_check"
export XDG_CACHE_HOME="$TMPDIR/cache"
mkdir -p "$XDG_CACHE_HOME"
echo 'bash code/verify.sh'
date -u
for f in logs/sources_first.log logs/*_checked.log; do
    test "$(tail -1 "$f")" = "exit 0"
    echo "$f complete"
done
for src in code/*.sh; do bash -n "$src"; done
grep -E '^[0-9a-f]{64}' logs/check_checked.log | sha256sum -c -
"$PY" - <<'PY'
import ast
import hashlib
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd

for p in Path('code').glob('*.py'):
    ast.parse(p.read_text())
n=0
for md in Path('.').glob('*.md'):
    for target in re.findall(r'\]\(([^)]+)\)',md.read_text()):
        file,_,anchor=target.partition('#')
        dst=md.parent/file
        assert dst.exists(), (md,target)
        if anchor:
            headings=re.findall('^#+ (.*)$',dst.read_text(),re.M)
            assert anchor in [v.lower().replace(' ','-') for v in headings], target
        n+=1
print('local links',n)
for row in pd.read_csv('results/portable_files.tsv',sep='\t').itertuples():
    p=Path('../..')/row.research_path
    with p.open('rb') as fd:
        assert hashlib.file_digest(fd,'sha256').hexdigest()==row.sha256
print('portable input hashes OK')
q=pd.read_csv('results/figure.tsv',sep='\t')
s=pd.read_csv('results/response_rank.tsv',sep='\t').iloc[0]
a=q.groupby(['exposure','response']).pearson_r.first().unstack()
m=a.loc[['emseq_CAC','P13_change'],['F_T','F_share']].to_numpy()
np.testing.assert_allclose(np.linalg.det(m),s.det,rtol=1.e-10)
np.testing.assert_allclose(q.effect,(q.F1+q.F2)/2,rtol=1.e-9)
assert q.groupby(['exposure','response']).bins.sum().eq(85645).all()
print('correlations',m,'determinant',s.det)
ET.parse('results/profiles.svg')
print('SVG and figure values OK')
PY
pdftotext results/profiles.pdf - | grep -E 'Total modified CG tracks|85,645|Bap1 mutant'
date -u
echo 'exit 0'
