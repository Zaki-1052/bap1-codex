# investigations/polycomb/code/mask_quantify.py
"""Trace reference-dependent read losses at the mate, fragment and K36-selected window levels."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from helpers import AUTO, LENGTHS, TAB, hash_file, read, write
from mask_compare import INDICES, PANEL, STORE, save
from mask_intervals import Hidden, get_mask

SCOPES={'pilot':1,'adult':8,'all':16}
LABELS=['hard','full']
STATES=['none','one_mate','two_unpaired','proper_other','autosome_low','autosome_high']
MODES=['hard','full','hard_unique','full_unique','same_coordinates','gained','lost','changed_full','changed_hard']
KEY=['key','chrom','panel','region']


def source(r):
    k=r.run_accession
    proof=json.loads((STORE/(k+'_complete.json')).read_text())
    assert proof['source_md5']==r.md5 and proof['run']==k
    assert proof['indices']==hash_file(INDICES)
    f=STORE/(k+'.parquet')
    assert hash_file(f)==proof['sha']
    return f,proof


def position(frame, label):
    d=frame[[c for c in frame if c.startswith(label+'_')]].copy()
    d.columns=d.columns.str.removeprefix(label+'_')
    x=d.state.to_numpy(copy=True)
    auto=d.ch.le(19)&d.ch.gt(0)
    assert auto[~d.state.eq(3)].sum()==0
    x[auto]=4
    x[auto&d.mapq.ge(30)]=5
    d['outcome']=x
    d['left']=np.minimum(d['first'],d['second']).astype('i8')
    d['right']=np.maximum(d['first']+d.len1,d['second']+d.len2).astype('i8')
    d['span']=d.right-d.left
    d['mid']=d.left+(d.span-1)//2
    return d


def mask_paths(d,mask):
    # A CIGAR deletion contributes to the reference interval of its read. These tests
    # concern alignment visibility on the reference, not a count of the sequenced Ns.
    hard=np.full(len(d),'outside_HQ',dtype='<U16')
    subset=d[d.outcome.eq(5)]
    for c,x in subset.groupby('ch'):
        op=mask['chr'+str(c)]
        a=op.overlaps(x['first'],x['first']+x.len1)
        b=op.overlaps(x['second'],x['second']+x.len2)
        v=op.overlaps(x.left,x.right)
        assert not np.any((a|b)&~v)
        level=np.select([a&b,a|b,v],['both_mates','one_mate','gap_only'],default='no_contact')
        hard[x.index]=level
    assert (hard!='outside_HQ').sum()==len(subset)
    return hard


def selected(frame,mask,key,expected_strata=16):
    p={k:position(frame,k) for k in LABELS}
    full=p['full'];hard=p['hard']
    f=full.outcome.eq(5)
    h=hard.outcome.eq(5)
    shared=f&h
    same=shared&full.ch.eq(hard.ch)&full.left.eq(hard.left)&full.right.eq(hard.right)&full.forward.eq(hard.forward)
    status=pd.DataFrame(dict(hard=np.take(STATES,hard.outcome),full=np.take(STATES,full.outcome),
                             same=same,altered_both=shared&~same,block=frame.stratum))
    counts=status.groupby(['hard','full']).agg(pairs=('same','size'),identical=('same','sum'),
                                      changed=('altered_both','sum')).reset_index()
    assert counts.pairs.sum()==len(frame)
    status['n']=1
    status['proper_full']=full.state.eq(3)
    status['proper_hard']=hard.state.eq(3)
    status['full_HQ']=f
    status['hard_HQ']=h
    totals=status.groupby('block')[['n','proper_hard','proper_full','hard_HQ','full_HQ','same','altered_both']].sum().reset_index()
    assert len(totals)==expected_strata
    transitions=[]
    reads={}
    for label,x in p.items():
        keep=x.outcome.eq(5)
        local=mask_paths(x,mask)
        sizes=np.select([x.span.lt(120),x.span.le(220)],['short','mono'],default='long')
        other=h if label=='full' else f
        classified=pd.DataFrame(dict(contact=local,size=sizes,same=same,
                              other=other,displaced=shared&~same,missing=~other))
        parts=classified[keep].groupby(['contact','size']).agg(n=('same','size'),also_HQ=('other','sum'),
                 identical=('same','sum'),displaced=('displaced','sum'),missing=('missing','sum')).reset_index()
        assert int(parts.n.sum())==int(keep.sum())
        assert (parts.n==parts.identical+parts.displaced+parts.missing).all()
        transitions.append(parts.assign(reference=label))
        clear=x[keep]
        reads[label]=clear
        reads[label+'_unique']=clear[~clear.duplicated(['ch','left','right'])]
    reads['same_coordinates']=full[same]
    reads['gained']=full[f&~h]
    reads['lost']=hard[h&~f]
    reads['changed_full']=full[shared&~same]
    reads['changed_hard']=hard[shared&~same]
    assert set(reads)==set(MODES)
    return reads,counts.assign(**key),totals.assign(**key),pd.concat(transitions).assign(**key)


def tally(reads,window,unit_id,units):
    """Midpoints in half-open mm10 intervals. For gene interiors sum disjoint tiles."""
    counts=np.zeros((len(units),len(MODES)),dtype='i4')
    checks=0
    for column,mode in enumerate(MODES):
        hits=reads[mode]
        n=0
        obs=np.zeros(len(window),dtype='i4')
        groups=hits.groupby('ch').indices
        for chrom,idx in window.groupby('chrom').indices.items():
            c=int(chrom[3:])
            where=groups.get(c)
            if where is None:
                assert mode in ['lost','changed_full','changed_hard','gained']
                continue
            mid=hits.mid.to_numpy()[where]
            assert mid.min()>=0 and mid.max()<LENGTHS[chrom]
            n+=len(mid)
            region=window.iloc[idx]
            order=np.sort(mid)
            obs[idx]=np.searchsorted(order,region.end)-np.searchsorted(order,region.start)
            for group in region.groupby('panel').indices.values():
                j=idx[group[len(group)//2]]
                exact=np.count_nonzero((mid>=window.start.iat[j])&(mid<window.end.iat[j]))
                assert obs[j]==exact
                checks+=1
        assert int(n)==len(hits)
        counts[:,column]=np.bincount(unit_id,weights=obs,minlength=len(units)).astype('i4')
        assert counts[:,column].sum()==obs.sum()
    y=pd.DataFrame(counts,columns=MODES)
    np.testing.assert_array_equal(y.full,y.gained+y.changed_full+y.same_coordinates)
    np.testing.assert_array_equal(y.hard,y.lost+y.changed_hard+y.same_coordinates)
    assert (y.full_unique<=y.full).all() and (y.hard_unique<=y.hard).all()
    return counts,checks


def measure(r,mask,window,unit_id,units):
    f,proof=source(r)
    cache=STORE/(r.run_accession+'_counts.npz')
    log=STORE/(r.run_accession+'_counts.json')
    hashes=dict(script=hash_file(Path(__file__)),windows=hash_file(TAB/'mask_windows.tsv.gz'),
                units=hash_file(TAB/'mask_units.tsv.gz'),direct=proof['sha'])
    if log.is_file():
        qc=json.loads(log.read_text())
        assert qc['inputs']==hashes and qc['sha']==hash_file(cache)
        return qc
    table=pd.read_parquet(f,use_threads=False)
    assert len(table)==proof['posttrim'] and table.spot.is_unique
    key=dict(run=r.run_accession,label=r.label,stage=r.stage,condition=r.condition,rep=int(r.rep))
    data,states,blocks,recovery=selected(table,mask,key)
    for k in LABELS:
        assert len(data[k])==proof[k+'_high']
    counts,n=tally(data,window,unit_id,units)
    np.savez_compressed(cache,values=counts)
    q=dict(inputs=hashes,sha=hash_file(cache),checks=n,
          metrics={**key,'total':len(table),**{k:len(v) for k,v in data.items()}},
          states=states.to_dict('records'),blocks=blocks.to_dict('records'),recovery=recovery.to_dict('records'))
    save(log,q)
    return q


def run(scope):
    panel=read(PANEL).iloc[:SCOPES[scope]]
    mask={c:Hidden(z) for c,z in get_mask().items()}
    table=read(TAB/'mask_windows.tsv.gz')
    units=read(TAB/'mask_units.tsv.gz')
    index=pd.MultiIndex.from_frame(units[KEY])
    unit_id=index.get_indexer(pd.MultiIndex.from_frame(table[KEY]))
    assert unit_id.min()>=0 and np.unique(unit_id).size==len(units)
    steps=[]
    for r in panel.itertuples(index=False):
        print('measuring',r.run_accession,flush=True)
        item=measure(r,mask,table,unit_id,units)
        steps.append(item)
        print(item['metrics'],flush=True)
    for key in ['states','blocks','recovery','metrics']:
        stores=[t[key] for t in steps]
        d=pd.DataFrame(stores) if key=='metrics' else pd.concat([pd.DataFrame(s) for s in stores],ignore_index=True)
        write(d,TAB/f'mask_{scope}_{key}.tsv')
    verification=pd.DataFrame([dict(run=t['metrics']['run'],checks=t['checks'],sha=t['sha'],**t['inputs']) for t in steps])
    write(verification,TAB/f'mask_{scope}_proofs.tsv')


if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('scope',choices=list(SCOPES))
    run(arg.parse_args().scope)
