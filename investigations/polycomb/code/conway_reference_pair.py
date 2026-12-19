# investigations/polycomb/code/conway_reference_pair.py
"""Compare mapping of the same pilot IP and input between the laboratory and full mm10 indices."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from conway_align import DT,PROFILE,PRODUCTS,SRC
from conway_bins import BINS,aggregate
from helpers import AUTO,TAB,read,write,hash_file
from mask_intervals import Hidden,get_mask

ARMS={'hard':SRC,'full':PRODUCTS}
IP='SRR14552224'


def mappings(name,root,species):
    source=root/'mapped_pilot'
    permit=json.loads((root/'read_meta'/(IP+'_blocks.json')).read_text())
    expected=[row for row in permit['parts'] if row['species']==species]
    final=0
    arrays=[]
    for note in expected:
        offset=note['offset']
        assert final==offset
        path=source/f'{species}_{offset}.bin'
        assert note==json.loads(path.with_suffix('.json').read_text())
        assert hash_file(path)==note['sha']
        rec=np.fromfile(path,DT)
        assert len(rec)==note['mapped']+note['suppressed']
        arrays.append(rec)
        final+=note['number']
    total=np.concatenate(arrays)
    assert final==1955637 and np.unique(total['spot']).size==len(total)
    print(name,species,final,'spots',len(total),'reported',flush=True)
    return total[np.argsort(total['spot'])]


def spots():
    pairs={};fly={}
    for name,root in ARMS.items():
        x=mappings(name,root,'mouse')
        y=mappings(name,root,'fly')
        fly[name]=y
        use=(x['ch']>0)&(x['ch']<=19)&~np.isin(x['spot'],y['spot'],assume_unique=True)
        a=x[use]
        path=root/'aligned'/(IP+'.parquet')
        meta=json.loads((root/'read_meta'/(IP+'_complete.json')).read_text())
        assert hash_file(path)==meta['sha256']
        t=pd.read_parquet(path,use_threads=False)
        assert len(t)==len(a)==meta['autosomes']
        np.testing.assert_array_equal(a['ch'][np.argsort(a['ch'])],t.ch)
        compare=pd.DataFrame(a).sort_values(['ch','left','span','forward','spot']).reset_index(drop=True)
        for key in ['ch','left','span','forward']:
            np.testing.assert_array_equal(t[key],compare[key])
        pairs[name]=a
    np.testing.assert_array_equal(fly['full'],fly['hard'])
    hard,full=pairs['hard'],pairs['full']
    common,i,j=np.intersect1d(hard['spot'],full['spot'],return_indices=True,assume_unique=True)
    same=np.logical_and.reduce([hard[q][i]==full[q][j] for q in ['ch','left','span','forward']])
    data=dict(run=IP,after_pairs=1955637,hard=len(hard),full=len(full),both=len(common),
         hard_only=len(hard)-len(common),full_only=len(full)-len(common),
         same=int(same.sum()),changed=int((~same).sum()))
    write(pd.DataFrame([data]),TAB/'conway_pilot_pairs.tsv')
    print(data,flush=True)
    coincident=np.zeros(len(full),bool);coincident[j]=True
    matched=np.zeros(len(full),bool);matched[j]=same
    mask=get_mask()
    rows=[]
    for key,ix in [('both_same',matched),('both_changed',coincident&~matched),('new',~coincident)]:
        x=full[ix]
        inside=any_n=0
        for index,c in enumerate(AUTO,1):
            r=x[x['ch']==index]
            op=Hidden(mask[c])
            mid=r['left']+(r['span']-1)//2
            inside+=int(op.overlaps(mid,mid+1).sum())
            any_n+=int(op.overlaps(r['left'],r['left']+r['span']).sum())
        rows.append(dict(run=IP,subset=key,n=len(x),new_N_at_midpoint=inside,new_N_anywhere_in_span=any_n))
    write(pd.DataFrame(rows),TAB/'conway_pilot_position.tsv')
    print(pd.DataFrame(rows).to_string(index=False),flush=True)


def profile():
    hard=read(TAB/'conway_hard_pilot_qc.tsv')
    full=read(TAB/'conway_pilot_qc.tsv')
    assert full.run.equals(hard.run) and len(full)==2
    grid=pd.read_parquet(BINS,use_threads=False)
    groups=aggregate(grid,50)
    result=[]
    for i,r in full.iterrows():
        values={};proof={}
        for name,x in ARMS.items():
            proof[name]=json.loads((x/'read_meta'/(r.run+'_trim.json')).read_text())
            src=x/'counts'/(r.gsm+'.npz')
            check=json.loads(src.with_suffix('.json').read_text())
            assert hash_file(src)==check['sha']
            with np.load(src) as z:
                y=z['all']
            assert len(y)==len(grid)
            items=[]
            for chrom in AUTO:
                v=y[grid.chrom.eq(chrom).to_numpy()]
                items.append(v[:len(v)//10*10].reshape(-1,10).sum(axis=1))
            output=np.concatenate(items)
            assert len(output)==len(groups)
            values[name]=output
        for key in ['md5','selected','trimmed','after_pairs','ranges']:
            assert proof['full'][key]==proof['hard'][key]
        for category,where in [('all',~groups.masked),('active',~groups.masked&groups.active),('intergenic',~groups.masked&groups.quiet)]:
            a=values['hard'][where];b=values['full'][where]
            result.append(dict(run=r.run,sample=r.title,group=category,n=len(a),mean_hard=a.mean(),mean_full=b.mean(),
                      hard_empty=int((a==0).sum()),full_empty=int((b==0).sum()),rho=spearmanr(a,b).statistic,
                      hard_normalizer=hard.rx.iat[i],full_normalizer=r.rx,hard_fly=hard.fly_only.iat[i],
                      full_fly=r.fly_only,hard_autosomal=hard.autosomes.iat[i],full_autosomal=r.autosomes))
    table=pd.DataFrame(result)
    write(table,TAB/'conway_pilot_comparison.tsv')
    print(table.round(4).to_string(index=False))


if __name__=='__main__':
    assert PROFILE=='full'
    spots()
    profile()
