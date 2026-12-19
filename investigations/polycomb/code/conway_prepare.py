# investigations/polycomb/code/conway_prepare.py
"""Precheck the first twelve E14 archive proofs and grid caches without evaluating a genotype contrast."""
import pandas as pd

from conway_counts import PROFILE,ROSTER,TAB,BINS,read,write,count_one,measured
from conway_manifest import READS


def run():
    assert PROFILE=='full' and READS==2000000
    x=read(ROSTER).iloc[:12]
    assert x.cell.to_list()==['vec_wt']*7+['vec_ko']*5
    assert not ((x.cell=='vec_ko')&(x.mark=='tri')).any()
    peaks=read(TAB/'conway_peak_sources.tsv').set_index('gsm')
    grid=pd.read_parquet(BINS,use_threads=False)
    records=[]
    for r in x.itertuples(index=False):
        info,_,blocks=measured(r)
        check=count_one(grid,r,peaks)
        assert info['selected']==READS and info['source_md5']==r.md5
        assert info['sha256']==check['source'] and info['autosomes']==sum(blocks['auto'])
        records.append(dict(gsm=r.gsm,run=r.run_accession,cell=r.cell,mark=r.mark,
                 selected=info['selected'],used=info['used'],mapped=info['autosomes'],
                 placed=check['placed'],usable=check['usable'],checked=check['checks'],
                 source_sha=check['source'],grid_sha=check['grid'],count_sha=check['sha']))
        print(r.gsm,r.run_accession,r.cell,r.mark,'checked',info['autosomes'],flush=True)
    write(pd.DataFrame(records),TAB/'conway_ev_preparation.tsv')


if __name__=='__main__':
    run()
