# investigations/polycomb/code/conway_runtime.py
"""Summarize the elapsed time of complete, checked mESC alignment segments.

The present host load can change. Timings describe verified segments and
do not guarantee a particular rate for future libraries or thread counts.
"""
import argparse
from datetime import datetime
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

from conway_counts import READ_DATA,PROFILE
from helpers import HERE,TAB,read,write

def stamp(text):
    return datetime.fromisoformat(text)


def segments():
    assert PROFILE=='full'
    runs=read(TAB/'conway_libraries.tsv').set_index('run_accession')
    for path in sorted((HERE/'logs').glob('esc_full_step_*.log')):
        text=path.read_text()
        if not text.splitlines() or not text.splitlines()[-1].startswith('exit 0 at '):
            continue
        command=re.search(r'([^\s]+) [^\s]*/compact (mouse|fly) - [^\s]*/(SRR\d+)/(?:mouse|fly)_(\d+)\.bin',text)
        if not command:
            continue
        _,species,run,offset=command.groups()
        number,threads=re.findall(r"'number': (\d+), 'threads': (\d+), 'mapped':",text)[0]
        status=re.search(r'([^\s]+) mapper status 0 reader status 0',text)
        assert status
        start=stamp(text.splitlines()[0])
        stopped=stamp(text.splitlines()[-1].split()[-1])
        mapping=stamp(status.group(1))-stamp(command.group(1))
        elapsed=(stopped-start).total_seconds()
        assert 0<mapping.total_seconds()<=elapsed+1.
        yield dict(step=int(path.stem.split('_')[-1]),run=run,number=int(number),offset=int(offset),
            library=int(runs.at[run,'step'])+1,species=species,threads=int(threads),
            seconds=mapping.total_seconds(),total=elapsed,interleaved='conway_interleaved.py --threads' in text,
            log=path.name)


def main(label):
    t=pd.DataFrame(segments()).sort_values('step').reset_index(drop=True)
    assert not t.duplicated(['run','species','offset']).any()
    t['thread_minutes_per_million']=t.seconds*t.threads/t.number*1.e6/60.
    z=t.groupby(['library','run','species']).agg(
       pairs=('number','sum'),minutes=('total',lambda x:x.sum()/60.),
       min_threads=('threads','min'),max_threads=('threads','max'),complete=('species','size')).reset_index()
    for i,row in z.iterrows():
        proof=READ_DATA/(row.run+'_trim.json')
        n=json.loads(proof.read_text())['after_pairs']
        assert row.pairs<=n
        z.loc[i,'complete']=int(row.pairs==n)
    write(t,TAB/f'conway_{label}_steps.tsv')
    write(z,TAB/f'conway_{label}_cost.tsv')
    print(t.tail(12)[['log','run','library','species','threads','number','seconds',
        'total','thread_minutes_per_million']].round(2).to_string(index=False))
    print('Observed mapping including step overhead, threads denote the requested count',flush=True)
    print(z.tail(14).round(2).to_string(index=False))
    for n in sorted(t.threads.unique()):
        g=t[(t.threads==n)&(t.number>250000)]
        stat=g.groupby('species').thread_minutes_per_million.agg(['median','min','max','count'])
        print('Threads',n,stat.round(2).to_string())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label',choices=['current','after_four','after_seven','finished'])
    main(p.parse_args().label)
