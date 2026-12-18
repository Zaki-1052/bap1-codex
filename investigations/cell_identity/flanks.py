# investigations/cell_identity/flanks.py
"""Targeted Eomes flanking regions relative to RING1B-gain peaks and body."""
from chromatin import *
from external_contrasts import compare
from common import load_cg
from itertools import product

chrom='chr9'
start,end=118450000,118502000

def ring_comparison():
    rows=[]
    for spec in ['core','near','body']:
        y=fetch('ring',spec)
        y=y.loc[y.clean&y.direction.eq('gain')&y.ncg.gt(0)]
        a=y[['chrom','start','end','center','Fold','FDR','ncg','nref','any_island']].copy()
        b=100*cgrates(y).sum(axis=2)
        for age,g in CG.groupby('stage'):
            ctrl=g.loc[g.condition.eq('control')].index
            mut=g.loc[g.condition.eq('mutant')].index
            a[age+'_ctrl']=b[:,ctrl].mean(axis=1)
            a[age+'_mut']=b[:,mut].mean(axis=1)
            a[age+'_delta']=a[age+'_mut']-a[age+'_ctrl']
            a[age+'_avg']=b[:,g.index].mean(axis=1)
        if spec=='core':
            assert len(a)==756 and np.isclose(a.adult_delta.mean(),-4.5082292,atol=1e-5)
        a['rank']=a.adult_delta.rank(ascending=True,method='max')
        local=a.loc[a.chrom.eq(chrom)&a.center.between(start,end)]
        print(spec,len(a),'mean',a.adult_delta.mean(),'median',a.adult_delta.median())
        for _,r in local.iterrows():
            for definition in ['all','same_age_mean','early_mean']:
                others=a.loc[~a.index.isin(local.index)]
                if definition!='all':
                    col='adult_avg' if definition=='same_age_mean' else 'P12_avg'
                    others=others.loc[others.ncg.between(.5*r.ncg,2*r.ncg)&others[col].between(r[col]-5,r[col]+5)]
                rows.append(dict(**r.to_dict(),window=spec,n_total=len(a),comparison=definition,peers=len(others),
                                 median=others.adult_delta.median(),mean=others.adult_delta.mean(),
                                 at_least_as_low=int(others.adult_delta.le(r.adult_delta).sum())))
    a=pd.DataFrame(rows)
    save(a,'ring_neighbors.tsv')
    print(a.loc[a.window.eq('core'),['center','ncg','Fold','P12_delta','adult_ctrl','adult_mut','adult_delta','rank','comparison','peers','median','at_least_as_low']].round(3).to_string(index=False))

def local():
    # Identify regions from the initial 1 kb display. No discovery p values.
    labels={'upstream':(118468000,118470000),'promoter':(TSS-1000,TSS+1000),
            'body':(TSS,118486132),'interior':(118480000,118486000),
            'downstream':(118486000,118488000),'downstream_nonoverlap':(118486132,118488000)}
    pos,rates=load_cg(chrom)
    with np.load(W/'retained/wgbs/chr9.npz') as z:
        assert np.array_equal(pos,z['pos'])
        counts=z['counts']
        names=z['samples']
        assert names.tolist()==['ctrl_3139','ctrl_3200','mut_3201','mut_3391']
    keep=np.isfinite(rates).all(axis=(1,2))&(pos>=start)&(pos<end)
    dyads=pos[keep]
    b=rates[keep]*100.
    w=counts[keep]
    detail=pd.DataFrame(b.reshape(len(dyads),-1),columns=ecolumns())
    detail['pos']=dyads
    for i,name in enumerate(names):
        detail[name+'_m']=w[:,i,0];detail[name+'_u']=w[:,i,1]
    for i,label in enumerate(['mc','hmc','sum']):
        matrix=b[:,:,i] if i<2 else b.sum(axis=2)
        for age,g in CG.groupby('stage'):
            for cond,ix in g.groupby('condition'):
                detail[f'{age}_{cond}_{label}']=matrix[:,ix.index].mean(axis=1)
    save(detail,'cg_local.tsv.gz')
    summaries=[];libraries=[];wgbs=[];profiles={}
    for name,(left,right) in labels.items():
        ix=(dyads>=left)&(dyads<right)
        n=sum(ix)
        key=dict(region=name,start=left,end=right,nref=int(((pos>=left)&(pos<right)).sum()),ncg=n)
        profiles[name]=b[ix].astype(float).mean(axis=0)
        cg(summaries,libraries,key,profiles[name])
        for i,j in product([0,1],[2,3]):
            cov=w.sum(axis=2)
            use=ix&(cov[:,i]>0)&(cov[:,j]>0)
            nuse=int(use.sum())
            row=dict(**key,ctrl=names[i],mut=names[j],shared=nuse)
            if nuse:
                bs=100*w[use,:,0]/np.maximum(cov[use],1)
                row['delta_bs']=bs[:,j].mean()-bs[:,i].mean()
                row['delta_evoC']=np.mean((detail.adult_mutant_sum-detail.adult_control_sum)[use])
            wgbs.append(row)
    for name in ['upstream','downstream_nonoverlap']:
        cg(summaries,libraries,dict(region=name+'_minus_interior'),profiles[name]-profiles['interior'])
    s=pd.DataFrame(summaries)
    save(s,'cg_local_effects.tsv')
    save(pd.concat(libraries),'cg_local_samples.tsv')
    save(pd.DataFrame(wgbs),'cg_wgbs.tsv')
    print(s.loc[s.mark.eq('total')|s.region.eq('interior'),['region','ncg','stage','mark','wt','mut','delta','lo','hi','p_perm']].round(3).to_string(index=False))
    print(pd.DataFrame(wgbs).round(3).to_string(index=False))
    checks=[]
    for (name,mark),g in s.groupby(['region','mark']):
        a=g.set_index('stage').to_dict('index')
        checks.append(dict(region=name,mark=mark,**compare(a,'P12','adult')))
    save(pd.DataFrame(checks),'cg_interactions.tsv')
    # The same per-dyad grid must reproduce existing core summaries.
    common=s.loc[s.region.isin(['promoter','body'])]
    old=pd.read_table(OUT/'locus_effects.tsv').query("region in ['body','promoter'] and scale=='percentage_points'")
    j=common.merge(old,on=['stage','region','mark'])
    assert len(j)==12 and np.allclose(j.delta_x,j.delta_y,atol=.0001)

def region_tracks():
    tracks=pd.read_table(R/'results/core/individual_tracks.tsv').query("role=='primary' and mark=='ring'")
    a=pd.read_parquet(W/'retained/regions/tiles/chr9.parquet',columns=['start','end']+tracks.track.tolist(),
                      filters=[('start','>=',start),('start','<',end)])
    p=fetch('genes','tss').query("name=='Eomes'")
    rows=[]
    for name,g in [('promoter',p),('tile',a)]:
        for _,r in g.iterrows():
            sig=r[tracks.track].to_numpy(float)
            rows.append(tracks[['stage','mark','track','batch','condition']].assign(region=name,start=r.start,end=r.end,signal=sig))
            if name=='promoter':
                print('Ring log2 promoter',test(np.log2(sig),tracks.condition.eq('mut'),tracks.batch))
    save(pd.concat(rows),'ring_libraries.tsv')

if __name__=='__main__':
    local()
    ring_comparison()
    region_tracks()
