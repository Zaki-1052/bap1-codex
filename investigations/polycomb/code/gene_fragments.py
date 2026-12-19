# investigations/polycomb/code/gene_fragments.py
"""Recount public fragments in three nonoverlapping locations in the same 701 genes."""
import fragment_quant as fq
from age_interaction import estimate as compare_age
from side_evidence import *
from measure import coordinates,BASE as TILES
from datetime import datetime,timezone
import json,argparse

POSITIONS=['local','tss','interior']
METHODS=['map30','unique','mono']
def windows():
    tab=read(TAB/'gene_location_sites.tsv.gz')
    x=tab[tab.promoter_ok&tab.interior_ok].reset_index(drop=True)
    assert len(x)==701 and x.ensembl.is_unique
    allgenes=coordinates('genes')
    g=allgenes.set_index('ensembl').loc[x.ensembl]
    assert np.array_equal(g.tss,x.tss25)
    local=center_window(x,4001)
    tss=x.assign(start=x.tss25-1000,end=x.tss25+1000)
    assert ((local.end<=tss.start)|(tss.end<=local.start)).all()
    peak=center_window(read(OUT/'ub.tsv.gz').query('valid_summit'),4001)
    cols=['ensembl','chrom','start','end']
    tiles=[]
    for c in AUTO:
        genes=allgenes[allgenes.chrom.eq(c)].reset_index(drop=True)
        y=pd.read_parquet(TILES/'tiles'/(c+'.parquet'),columns=COLUMNS,use_threads=False)
        y=y[clean(y).clean&~overlap_mask(y,bed(GAPS))&~overlap_mask(y,peak)].reset_index(drop=True)
        i,j=find_overlaps(y,genes).T
        use=genes.ensembl.to_numpy()[j]
        good=(np.bincount(i,minlength=len(y))[i]==1)&np.isin(use,x.ensembl)
        good &= (y.start.to_numpy()[i]>=genes.start.to_numpy()[j]+2000)&(y.end.to_numpy()[i]<=genes.end.to_numpy()[j]-2000)
        u=y.iloc[i[good]].copy()
        u['ensembl']=use[good]
        tiles.append(u)
    other=pd.concat(tiles,ignore_index=True)
    n=other.groupby('ensembl').size().loc[x.ensembl].to_numpy()
    np.testing.assert_array_equal(n,x.interior_tiles)
    assert not overlap_mask(other,local).any()
    # Every interior tile is >2 kb from its own gene boundaries.
    s=other.ensembl.map(x.set_index('ensembl').tss25)
    assert ((other.start>=s+1000)|(other.end<=s-1000)).all()
    data=pd.concat([local[cols].assign(area='local'),tss[cols].assign(area='tss'),other[cols].assign(area='interior')],ignore_index=True)
    assert data.start.ge(0).all() and data.end.le(data.chrom.map(LENGTHS)).all()
    write(data,TAB/'gene_fragment_intervals.tsv.gz')
    print('positions',data.area.value_counts().to_dict(),flush=True)

def sample(r,d):
    print(datetime.now(timezone.utc).isoformat(),r.key,flush=True)
    records=json.loads((fq.DEST/f'{r.key}.json').read_text())
    assert hash_file(r.path)==r.sha256==records['source']
    y=pd.read_parquet(r.path,use_threads=False)
    assert len(y)==r.expected and y.ch.is_monotonic_increasing
    by=y.groupby('ch').indices
    out={k:np.zeros(len(d),dtype='i4') for k in METHODS}
    for c,i in d.groupby('chrom').indices.items():
        seg=d.iloc[i]
        a=y.iloc[by[int(c[3:])]]
        left=a.left.to_numpy(dtype=int);span=a.span.to_numpy(dtype=int)
        mid=left+(span-1)//2
        m=a.mapq.to_numpy()>=30
        pick={'map30':m,'unique':m&fq.mark_unique(a),'mono':m&(span>=120)&(span<=220)}
        for k,keep in pick.items():
            u=np.sort(mid[keep])
            x0=np.searchsorted(u,seg.start);x1=np.searchsorted(u,seg.end)
            out[k][i]=x1-x0
            j=len(i)//2
            check=((mid>=seg.start.iat[j])&(mid<seg.end.iat[j])&keep).sum()
            assert int(check)==x1[j]-x0[j]
    return out,{k:records[k] for k in METHODS}

def run(lab):
    d=read(TAB/'gene_fragment_intervals.tsv.gz')
    w=read(TAB/'gene_cross_weights.tsv.gz').query("scheme=='projection'").copy().reset_index(drop=True)
    x=read(TAB/'gene_location_sites.tsv.gz').set_index('landmark').loc[w.landmark]
    assert x.ensembl.is_unique and w.id10.to_list()==x.id10.to_list() and len(x)==701
    w['ensembl']=x.ensembl.to_numpy()
    s=fq.inputs(lab,partial=(lab=='k4')).sort_values(['condition','rep']).reset_index(drop=True)
    n_expected={'early':8,'adult':8,'ac':10,'me1':8,'ub':12,'k4':7}[lab]
    assert len(s)==n_expected
    meta=read(R/'investigations/fragments/results/public_metadata.tsv').set_index('public_name').loc[s.label]
    assert meta.xml_title.str.endswith('control').to_list()==s.condition.eq('ctrl').to_list()
    print(meta[['age','sex','collection_date']].to_string(),flush=True)
    counts={k:{} for k in METHODS}
    depths=[]
    for r in s.itertuples():
        y,m=sample(r,d)
        for k in METHODS:counts[k][r.key]=y[k]
        depths.append(dict(key=r.key,**m))
    depth=pd.DataFrame(depths)
    out=[];signals=[];stats=[]
    for k in METHODS:
        values=pd.DataFrame(counts[k])
        values['bp']=d.end-d.start
        q=pd.concat([d[['ensembl','area']],values],axis=1).groupby(['area','ensembl']).sum().reset_index()
        assert len(q)==3*len(w)
        # Use independent prior counts to verify the entire intragenic summit column.
        _,prior=fq.matrix(lab,mode=k,partial=(lab=='k4'))
        local=q[q.area.eq('local')].set_index('ensembl').loc[x.ensembl,s.key]
        np.testing.assert_array_equal(local.to_numpy(),prior.loc[x.index,s.key].to_numpy())
        out.append(q.assign(mode=k))
        h,l=w.high.to_numpy(),w.low.to_numpy()
        fn=chromosome_draws(x.chrom.to_numpy())
        terms={}
        for area in POSITIONS:
            z=q[q.area.eq(area)].set_index('ensembl').loc[w.ensembl]
            rate=z[s.key].to_numpy()/depth[k].to_numpy()[None,:]*1.e6
            rate*=4001/z.bp.to_numpy()[:,None]
            upper=h@rate;lower=l@rate
            obs,boot=population_contrast(rate,h,l,fn,'ratio')
            terms[area]=obs,boot
            for j,r in s.iterrows():
                signals.append(dict(mode=k,area=area,key=r.key,label=r.label,condition=r.condition,rep=r.rep,
                      age=meta.age.iloc[j],sex=meta.sex.iloc[j],collection_date=meta.collection_date.iloc[j],
                      high=upper[j],low=lower[j],contrast=obs[j]))
        for area in ['tss','interior']:
            terms['local_minus_'+area]=(terms['local'][0]-terms[area][0],terms['local'][1]-terms[area][1])
        for area,(obs,boot) in terms.items():
            if lab=='k4':
                # Compare all seven as unpaired and then equal samples within nominal dates.
                assert meta.age.tolist()==['P68','P50','P60','P60','P50','P60','P60']
                late=obs[4:];base=obs[:4]
                low,high=welch4([base,late],[-1,1])
                b=boot[:,4:].mean(axis=1)-boot[:,:4].mean(axis=1)
                stats.append(dict(mode=k,area=area,pop='seven',estimate=late.mean()-base.mean(),
                           unpaired_low=low,unpaired_high=high,chr_low=np.quantile(b,.025),chr_high=np.quantile(b,.975)))
                obs,boot=obs[1:],boot[:,1:]
            z=effect(obs,boot)
            stats.append(dict(mode=k,area=area,pop='nominal',**z))
    write(pd.concat(out,ignore_index=True),TAB/f'gene_fragment_{lab}_counts.tsv.gz')
    write(depth,TAB/f'gene_fragment_{lab}_depth.tsv')
    write(pd.DataFrame(signals),TAB/f'gene_fragment_{lab}_samples.tsv')
    table=pd.DataFrame(stats)
    write(table,TAB/f'gene_fragment_{lab}_effects.tsv')
    print(table[table['mode'].eq('map30')][['area','pop','estimate','unpaired_low','unpaired_high','chr_low','chr_high']].round(3).to_string(index=False))

def age():
    groups={}
    for label in ['early','adult']:
        d=read(TAB/f'gene_fragment_{label}_samples.tsv')
        for (mode,area),x in d.groupby(['mode','area']):
            assert x.condition.to_list()==['ctrl']*4+['mut']*4
            assert x.rep.to_list()==list(range(1,5))*2
            groups[mode,area,label]=x.contrast.to_numpy()
    result=[]
    for mode in METHODS:
        for group in [*POSITIONS,'local_minus_tss','local_minus_interior']:
            vectors=[]
            for label in ['early','adult']:
                if group in POSITIONS:vectors.append(groups[mode,group,label])
                else:vectors.append(groups[mode,'local',label]-groups[mode,group.split('_')[-1],label])
            result.append(dict(mode=mode,area=group,**compare_age(vectors)))
    out=pd.DataFrame(result)
    write(out,TAB/'gene_fragment_age.tsv')
    print(out[['mode','area','early','adult','interaction','low','high']].round(3).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['windows','early','adult','ac','me1','k4','ub','age'])
    a=p.parse_args().action
    if a=='windows':windows()
    elif a=='age':age()
    else:run(a)
