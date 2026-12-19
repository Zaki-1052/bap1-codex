# investigations/polycomb/code/flat_counts.py
"""Verify count and source records while measuring H3K27me3 at independently positioned acetylated summits."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from anchors import COLUMNS,TAB,hash_file,read,write,center_window
from coding_counts import METHODS,roster,count_one


def query_sites():
    d=read(TAB/'flat_positions.tsv.gz')
    assert d.landmark.is_unique and d.epi_ac.all() and not d.epi_me3.any()
    checks=read(TAB/'joint_sites_all.tsv.gz')
    assert len(checks)==4752 and checks.landmark.is_unique
    def add(site,width,scope):
        return center_window(site,width).rename(columns={'landmark':'id'})[[*COLUMNS,'id']].assign(scope=scope)
    chosen=add(checks,4001,'check')
    intervals=pd.concat([add(d,4001,'local'),add(d,1001,'near'),
                         chosen,read(TAB/'coding_segments.tsv.gz')],ignore_index=True)
    # The same code independently validated all three gene populations and every
    # known location. Requiring them here keeps all those integrity tests intact.
    assert intervals.end.gt(intervals.start).all() and not intervals.duplicated(['scope','id','start','end']).any()
    return intervals,chosen


def run(age):
    x=roster(age)
    original=read(TAB/f'raw_{age}_samples.tsv').set_index('key').loc[x.key]
    assert x.condition.to_list()==original.condition.tolist()==['ctrl']*4+['mut']*4
    assert x.rep.to_list()==original.rep.to_list()==[1,2,3,4]*2
    assert x.sha256.to_list()==original.sha256.to_list()
    d,chosen=query_sites()
    keep=d.scope.isin(['local','near'])
    info=[];results={m:{} for m in METHODS}
    for sample in x.itertuples(index=False):
        y,summary=count_one(sample,d,chosen)
        info.append(summary)
        for m in METHODS:
            results[m][sample.key]=y[m][keep]
    final=x.merge(pd.DataFrame(info),on='key',validate='1:1')
    np.testing.assert_array_equal(final.map30,original.map30)
    np.testing.assert_array_equal(final.unique,original.unique)
    target=d.loc[keep,['scope','id']].rename(columns={'id':'landmark'}).reset_index(drop=True)
    counts=[]
    for m in METHODS:
        v=pd.concat([target,pd.DataFrame(results[m])],axis=1)
        assert not v.duplicated(['scope','landmark']).any()
        a=v.query("scope=='local'").set_index('landmark')
        b=v.query("scope=='near'").set_index('landmark').loc[a.index]
        assert (a[x.key].to_numpy()>=b[x.key].to_numpy()).all()
        counts.append(v.assign(mode=m))
    print(final[['key','age','condition','rep',*METHODS,'checks']].to_string(index=False),flush=True)
    print('summits per width',len(a),'same independent count controls',len(chosen),flush=True)
    write(final,TAB/f'flat_{age}_sources.tsv')
    write(pd.concat(counts,ignore_index=True),TAB/f'flat_{age}_counts.tsv.gz')


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('age',choices=['early','adult'])
    run(a.parse_args().age)
