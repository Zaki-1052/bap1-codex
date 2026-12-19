# reviews/em_alternatives/check.py
"""Audit links and recover all summary point estimates and stratum means from saved screen tables."""
from pathlib import Path
import re
import pandas as pd
import numpy as np
from common import read,hash_file

here=Path(__file__).resolve().parent
out=here/'results'
for p in here.glob('*.md'):
    links=re.findall(r'\]\(([^)]+)\)',p.read_text())
    for name in links:
        if not name.startswith('https://'):
            assert (p.parent/name.split('#')[0]).exists(),(p,name)
    print(p.name,len(links),'links checked for local file existence')
for f in sorted(out.glob('*_screens.tsv.gz')):
    stem=f.name.split('_screens.tsv.gz')[0]
    frame=read(f,dtype={'screen':str})
    summary=read(out/(stem+'.tsv'))
    keys=summary.columns[:summary.columns.get_loc('metric')].tolist()
    metrics=list(summary.metric.unique())
    assert set(metrics).issubset(set(frame.columns))
    assert (frame.screen.str[1]!=frame.pair.str[1]).all()
    assert not frame.duplicated(keys+['pair','screen']).any()
    g=frame.groupby(keys+['pair'],dropna=False)
    assert g.size().eq(2).all()
    values=g[metrics].mean().reset_index().melt(id_vars=keys+['pair'],var_name='metric')
    corr=values.pivot(index=keys+['metric'],columns='pair',values='value')
    base=summary.set_index(keys+['metric']).loc[corr.index]
    assert len(base)==len(summary)
    np.testing.assert_allclose(base[corr.columns].values,corr.values,atol=5.e-7)
    np.testing.assert_allclose(base.value.values,corr.mean(1).values,atol=5.e-7)
    print(stem,len(summary),'matches')
for p in sorted([*out.glob('*'),here/'alternatives.pdf',here/'alternatives.png']):
    print(hash_file(p),str(p.relative_to(here)))
