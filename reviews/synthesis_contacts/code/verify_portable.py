# reviews/synthesis_contacts/code/verify_portable.py
"""Recompute the key Phase 2 contrasts from the download using only standard Python."""
import csv
import gzip
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean

ROOT=Path(__file__).resolve().parents[1]


def read(path):
    opening=gzip.open if str(path).endswith('.gz') else open
    with opening(path,'rt',newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')


def average_change(vals):
    def avg(gt): return mean(v for k,v in vals.items() if '_'+gt+'_' in k)
    assert len(vals)==6
    return avg('mut')-avg('ctrl')


def compare(v,x):
    assert math.isclose(v,x,abs_tol=1.e-9,rel_tol=1.e-9),(v,x)


def main():
    contrasts={}
    for row in read(ROOT/'results/contrasts.tsv'):
        if row['scheme']=='balanced':
            contrasts[(row['panel'],row['band'],row['comparison'],row['metric'])]=float(row['delta_log2'])
    block=defaultdict(lambda:[0.,0.,0.])
    n_lib=0
    for f in sorted((ROOT/'data').glob('*_M?_blocks.tsv.gz')):
        n_lib+=1
        for row in read(f):
            if row['scheme']!='balanced':continue
            v=block[(row['sample'],row['panel'],row['band'])]
            for j,k in enumerate(['observed','uniform','conditional']): v[j]+=float(row[k])
    assert n_lib==12
    stats=defaultdict(dict)
    for (sample,panel,band),(o,u,m) in block.items():
        for k,value in [('enrichment',o/u),('margins',m/u),('preference',o/m)]:
            stats[panel,band,sample.split('_')[0],k][sample]=math.log2(value)
    for key,v in stats.items():
        value=average_change(v)
        compare(value,contrasts[key])
        if key[0] in ['hub','ordinary','hub_joint'] and key[3]=='preference':
            print(key,round(value,5),round(100*(2**value-1),3),'percent')
    assert len(stats)==13*4*2*3
    loops=defaultdict(lambda:[0.,0.,0.])
    for r in read(ROOT/'data/loop_blocks.tsv.gz'):
        if r['scheme']=='balanced' and r['panel']=='both_PC' and r['sample'].startswith('adult_'):
            v=loops[r['sample'],r['selection']]
            for j,k in enumerate(['observed','uniform','conditional']): v[j]+=float(r[k])
    for r in read(ROOT/'results/short_loops.tsv'):
        if r['panel']=='both_PC' and r['scheme']=='balanced' and r['comparison']=='adult':
            which=r['selection']; metric=r['metric']
            vals={}
            for (sample,selection),(o,u,m) in loops.items():
                if which==selection: vals[sample]=math.log2(dict(enrichment=o/u,margins=m/u,preference=o/m)[metric])
            val=average_change(vals)
            compare(val,float(r['delta_log2']))
            print('Adult short Polycomb pairs selected in',which,metric,round(100*(2**val-1),3),'percent')
    mark=defaultdict(lambda:defaultdict(list))
    for r in read(ROOT/'results/marks_by_library.tsv'):
        v=float(r['top']); b=float(r['other'])
        value=v-b if r['assay']=='pc1' else math.log2(v/b)
        compare(value,float(r['value']))
        key=r['assay'],r['stage'],r['reference'],r['mask']
        mark[key][r['condition']].append(value)
    for r in read(ROOT/'results/marks.tsv'):
        if r['quantity']=='value':
            key=r['assay'],r['stage'],r['reference'],r['mask']
            z=mark[key]
            compare(mean(z['mut'])-mean(z['ctrl']),float(r['delta']))
    print('Checked 312 group effects, 6 loop effects and',len(mark),'chromatin and PC1 comparisons.')


if __name__=='__main__': main()
