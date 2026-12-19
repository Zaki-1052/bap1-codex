# investigations/sequence/em_controls.py
"""Per-library methylated and unmethylated spike behavior from the published raw data."""
from stream import *
from gu_validate import reference
from grid import pref
import numpy as np
import pandas as pd
from scipy.stats import t as student
from scipy.stats import linregress

CONTROLS=['plasmid_puc19c','phage_lambda']
RULES=['main','mate1','mate2','exact','long','strict','all_pairs','remove_hot','drop_high','drop_end']
KEYS=['name','reverse','start','length']
CATS=['material','genotype','run','rep']


def subset(r,slot):
    path=DEST/(r.run+'_'+slot)
    report=path/'complete.json'
    meta=json.loads(report.read_text())
    d=meta['label']
    sra=read(TAB/"gu_sequencing.tsv").set_index("run").loc[r.run]
    assert d["run"]==r.run and d["slot"]==slot and d["sra_md5"]==sra.md5
    assert sra.archive==d["sra_url"] and sra.spots==r.spots and sra.gsm==r.gsm
    assert (d['start'],d['end'])==coords(r,slot)
    for name,digest in meta['products'].items():assert hash_file(path/name)==digest
    assert d['reference']==hash_file(REF) and d['program']==hash_file(PROGRAM)
    data=pd.read_parquet(path/'calls.parquet',use_threads=False)
    assert len(data)==meta['n_calls']
    counts=pd.DataFrame(meta['diagnostic'])
    assert data.spot.nunique()==counts.paired.sum()
    data['block']=slot
    return data,counts.assign(block=slot,start=d['start'],end=d['end'])


def valid_reads(r,slots):
    pieces=[];counts=[]
    for loc in slots:
        p,c=subset(r,loc)
        pieces.append(p);counts.append(c)
    all_data=pd.concat(pieces,ignore_index=True).sort_values(['spot','mate','cycle'])
    assert not all_data.duplicated(['spot','mate','cycle']).any()
    assert all_data.errors.le(4).all() and all_data.retained.isin([0,1]).all()
    costs=all_data.drop_duplicates('spot')
    repeated=costs.loc[costs.duplicated(KEYS),'spot']
    all_data['duplicate']=all_data.spot.isin(repeated)
    all_data['dyad']=all_data.pos0-all_data.reverse
    all_data['boundary']=all_data.offset.between(10,all_data.length-11)
    return all_data,pd.concat(counts,ignore_index=True)


def keep(d,mode='main'):
    s=15 if mode=='strict' else 10
    q=30 if mode=='strict' else 20
    sel=d.cycle.between(s,150-s)&d.phred.ge(q)&d.offset.between(s,d.length-1-s)
    if mode!='all_pairs':sel&=~d.duplicate
    if mode in ['mate1','mate2']:sel&=d.mate.eq(int(mode[-1]))
    if mode=='exact':sel&=d.errors.eq(0)
    if mode=='long':sel&=d.length.between(302,650)
    if mode=='remove_hot':sel&=~(d.name.eq(CONTROLS[0])&d.dyad.between(216,328))
    if mode=='drop_end':
        sel&=~(d.name.eq(CONTROLS[0])&((d.start+d.length)>2686))
    v=d[sel].drop_duplicates(['spot','offset'])
    if mode=='drop_high':
        # Identify potential non-conversion on the same fragment, without
        # using the CG calls whose apparent protection is under study.
        u=v[~v.cg.astype(bool)].groupby('spot').retained.agg(['size','mean'])
        allowed=u.index[(u['size']>=10)&(u['mean']<=.1)]
        v=v[v.spot.isin(allowed)]
    return v


def compute(data,meta,mode):
    s=data.groupby(['name','cg'],observed=True)
    obs=s.retained.agg(['size','sum']).rename(columns={'size':'opportunities','sum':'kept'})
    obs['fragments']=s.spot.nunique()
    obs['strand_positions']=s.pos0.nunique()
    obs['fraction']=obs.kept/obs.opportunities
    return obs.reset_index().assign(**meta,method=mode)


def sequences(df,ref,preferences):
    """Each positive-control observation carries the preference of that strand.

    Use circular indexing for coordinates close to the origin, separately flag
    pairs that cross it for a sensitivity restricted to linear alignments.
    """
    words,rev,scores,risk=preferences
    words_to_idx=dict(zip(words,range(len(words))))
    ok=[]
    for s,p in zip(df.reverse,df.pos0):
        seq=ref[CONTROLS[0],s]
        i=len(seq)-1-p if s==1 else p
        assert seq[i:i+2]=='CG'
        word=''.join(seq[(i+u)%len(seq)] for u in range(-3,5))
        ok.append(words_to_idx[word])
    tags=np.array(ok,int)
    joint=np.minimum(tags,rev[tags])
    df=df.reset_index(drop=True)
    df['context']=tags
    df['dyad_context']=joint
    for j,k in enumerate(pref.LABELS):
        df[k]=scores[-2,tags,j]
        df[k+'_pair']=scores[0,tags,j]
    return df


def lab_calls(ref,preferences):
    t=read(R/'investigations/assay_qc/em_control_calls.tsv.gz')
    for row in read(R/'investigations/assay_qc/em_inputs.tsv').itertuples():
        assert hash_file(P/'new/puc19_cpg'/Path(row.path).name)==row.sha256
    assert t.groupby('sample').size().eq(346).all()
    # Prior lab finding. Use the wider 20 bp margin around both ends for
    # these comparisons, retaining both genotypes and label every sample.
    t=t[~t.dyad.between(216,328)].copy()
    t['run']=t['sample']
    t['reverse']=t.strand.eq('R').astype(int)
    t['material']='Ferguson'
    t['rep']=t['sample'].str[-1]
    t['kept']=t.m
    t['opportunities']=t.coverage
    return sequences(t[CATS+['pos0','reverse','dyad','kept','opportunities']].copy(),ref,preferences)


def pref_fit(t):
    outcome=t.kept.to_numpy()/t.opportunities.to_numpy()
    data=[]
    for weighting in ['sites','reads','within_dyads']:
        if weighting=='within_dyads':
            q=t.set_index(['dyad','reverse'])
            rate=(q.kept/q.opportunities).unstack().reindex(columns=[0,1]).dropna()
            if len(rate)<12:continue
            y=(rate[0]-rate[1]).values
            x0=q.loc[[(dyad,0) for dyad in rate.index]].reset_index()
            x1=q.loc[[(dyad,1) for dyad in rate.index]].reset_index()
            assert x0.dyad.equals(x1.dyad)
            w=np.ones(len(y))
        else:
            y=outcome
            w=np.ones(len(y)) if weighting=='sites' else t.opportunities.values
        if len(y)<20:continue
        for model,features in [('oxidation',['TM']),('tet_one',['E1']),('alternative',['A']),
            ('joint',['TM','A','B','D1','gc','extra_cg']),('formation',['E1','A','B','D1','gc','extra_cg'])]:
            if weighting=='within_dyads':
                features=[f for f in features if f not in ['gc','extra_cg']]
                x=x0[features].to_numpy()-x1[features].to_numpy()
                if not np.max(abs(x))>0:continue
            else:x=t[features].to_numpy()
            mat=np.column_stack([np.ones(len(x)),x])
            if np.linalg.matrix_rank(mat)!=mat.shape[1]:continue
            b=np.linalg.lstsq(mat*np.sqrt(w[:,None]),100*y*np.sqrt(w),rcond=None)[0]
            for term,value in zip(features,b[1:]):
                data.append(dict(weight=weighting,model=model,feature=term,value=value,n=len(y)))
    return pd.DataFrame(data)


def physical(v,panel):
    p=v.groupby(['spot','name','cg'],observed=True).retained.agg(['size','sum']).reset_index()
    p['fraction']=p['sum']/p['size']
    p['over10']=p.fraction>.1
    p['over90']=p.fraction>.9
    pieces=p.groupby(['name','cg']).agg(n=('spot','size'),mean=('fraction','mean'),median=('fraction','median'),
                gt10=('over10','sum'),gt90=('over90','sum')).reset_index()
    return pieces.assign(**panel)


def run_control(slots,tag):
    rows=roster().query('mate==1')
    included=[];all_qc=[];profiles=[];per_block=[];fragments=[]
    records=[];lab=[]
    ref=reference()
    prefs=pref.load()
    for r in rows.itertuples():
        d,counts=valid_reads(r,slots)
        assert d.cg.isin([0,1]).all()
        meta={k:getattr(r,k) for k in CATS}
        # Conversion number reported in Supplementary Table 2. The computational
        # source of this global metric is not treated as a measured spike count.
        meta['reported']=r.reported
        all_qc.append(counts.assign(**meta))
        for mode in RULES:
            v=keep(d,mode)
            included.append(compute(v,meta,mode))
            if mode=='main':
                fragments.append(physical(v,meta))
                for name,z in v.groupby('block'):
                    per_block.append(compute(z,dict(**meta,block=name),mode))
                p=v.loc[(v.name==CONTROLS[0])&(v.cg==1)]
                if p.empty:continue
                assert not p.duplicated(['spot','pos0']).any()
                g=p.groupby(['pos0','reverse','dyad']).retained.agg(kept='sum',opportunities='size').reset_index()
                z=sequences(g.assign(**{k:meta[k] for k in CATS}),ref,prefs)
                assert z.groupby('dyad').dyad_context.nunique().max()==1
                profiles.append(z)
    gu=pd.concat(profiles,ignore_index=True)
    controls=pd.concat([gu,lab_calls(ref,prefs)],ignore_index=True)
    for key,t in controls.groupby(CATS):
        y=pref_fit(t)
        if len(y):records.append(y.assign(**dict(zip(CATS,key))))
    table=pd.concat(included,ignore_index=True)
    fits=pd.concat(records,ignore_index=True)
    write(pd.concat(all_qc),TAB/f'gu_counts_{tag}.tsv')
    write(pd.concat(per_block),TAB/f'gu_blocks_{tag}.tsv')
    write(pd.concat(fragments),TAB/f'gu_fragments_{tag}.tsv')
    write(table,TAB/f'gu_spike_{tag}.tsv')
    write(fits,TAB/f'gu_spike_slopes_{tag}.tsv')
    write(controls,TAB/f'gu_positive_{tag}.tsv.gz')
    print(table.query("method=='main' and cg==1").pivot(index=['material','genotype','run'],columns='name',
          values=['fragments','opportunities','kept','fraction']).round(4).to_string(),flush=True)
    print(fits.query("model=='oxidation'").pivot(index=['material','genotype','run'],columns='weight',
          values='value').round(3).to_string(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['prefix','quarter','final','late'])
    option=p.parse_args().mode
    targets={'prefix':SLOTS[:1],'quarter':SLOTS[:2],'final':SLOTS,'late':SLOTS[1:]}
    run_control(targets[option],option)
