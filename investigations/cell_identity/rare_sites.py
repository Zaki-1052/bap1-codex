# investigations/cell_identity/rare_sites.py
"""Measure bulk accessibility and histones at externally selected rarity markers."""
from chromatin import *
from external_contrasts import compare

m=pd.read_table(L/'samples.tsv')
x=pd.read_parquet(L/'loci/anchors.parquet')
c=np.memmap(L/'counts.i4',mode='r',dtype='<i4',shape=(len(m),261642))
assert np.array_equal(c.sum(axis=1),m.access_counts) and x.peak.is_unique
a=pd.read_parquet(L/'loci/near.parquet',columns=['index_anchor']+T.track.to_list(),use_threads=False)
assert np.array_equal(a.index_anchor,x.index)
y=a[T.track].to_numpy(float)
def total(mask):
    return c[mask].sum(axis=0)[x.order]
p63=m.Dev_stage.eq('P63')
p14=m.Dev_stage.eq('P14')
ubc=m.Cell_type.eq('UBC_mature')
gc=m.Cell_type.str.startswith(('GC_','GCP_'))
base=x.primary
main=base&x.ref_type.eq('UBC_diff')
chosen={'UBC_diff':np.flatnonzero(main)}
for kind in ['UBC_mature','Microglia','OPC','Interneuron_late','Oligodendrocyte','astro_Bergmann','GC_mature_P63']:
    target=m.Cell_type.eq(kind)
    for source,query,valid in [('both',p63,p63),('F',p63&m.Sex.eq('F'),p63&m.Sex.eq('M')),('M',p63&m.Sex.eq('M'),p63&m.Sex.eq('F'))]:
        # Absolute fraction favors elements with substantial selectivity in
        # a mixed preparation, in contrast to per-class accessibility.
        hits=total(query&target)
        denom=total(query)
        filt=base&(hits>=5)
        if source=='both':
            filt&=(total(query&target&m.Sex.eq('F'))>=1)&(total(query&target&m.Sex.eq('M'))>=1)
        share=hits/(denom+1)
        ranked=share[filt].argsort(kind='stable')[::-1]
        candidates=np.flatnonzero(filt)[ranked]
        print(kind,source,len(candidates),flush=True)
        for n in ([100,250,500] if source=='both' and kind=='UBC_mature' else [250]):
            if len(candidates)>=n:
                chosen[f'{kind}_{source}_{n}']=candidates[:n]
chosen['Eomes_promoter']=np.flatnonzero(x.chrom.eq('chr9')&x.center.between(TSS-1000,TSS+999))
chosen['Eomes_targets']=np.flatnonzero(x.target.eq('Eomes'))
chosen['Eomes_body']=np.flatnonzero(x.chrom.eq('chr9')&x.center.between(TSS,118486131))
print('Eomes sites', {k:len(v) for k,v in chosen.items() if k.startswith('Eomes')})
assert all(len(v) for v in chosen.values())
normal=[];loci=[];rows=[];libs=[];compare_rows=[]
for key,ix in chosen.items():
    sites=x.iloc[ix]
    loci.append(sites[['peak','chrom','center','order','ref_type','target']].assign(panel=key))
    for level,k in [('P63',p63),('P14',p14),('P07',m.Dev_stage.eq('P07')),('P04',m.Dev_stage.eq('P04'))]:
        for lib,g in m.loc[k].groupby('Lib'):
            v=c[g.index][:,sites.order].sum(axis=1)
            assert g.Sex.nunique()==1
            for label,flag in [('UBC',g.Cell_type.str.startswith('UBC_')),('Granule',gc[g.index]),
                               ('Source',g.Cell_type.eq(key.rsplit('_',2)[0])),('All',g.n.gt(0))]:
                n=g.loc[flag,'n'].sum()
                if n==0:continue
                z=int(v[flag].sum())
                tot=g.loc[flag,'access_counts'].sum()
                normal.append(dict(panel=key,stage=level,lib=lib,sex=g.Sex.iloc[0],cell=label,n_nuclei=n,
                                   n_sites=len(ix),count=z,at_sites=int(v.sum()),all_counts=tot,
                                   cpm_per_site=z/tot*1e6/len(ix),share=z/v.sum() if v.sum() else np.nan))
    for method,ix0 in [('all_distal',np.flatnonzero(base))]:
        val=y[ix].mean(axis=0)
        den=y[ix0].mean(axis=0)
        if val.min()<=0:print('Zero signal',key)
        else:summarize(rows,libs,dict(panel=key,n_loci=len(ix),scale=method),val,den)
    if key.startswith('UBC_'):
        val=y[ix].mean(axis=0)
        comparison=['Microglia','OPC','Interneuron_late','Oligodendrocyte','astro_Bergmann']
        den=np.mean([y[chosen[f'{kind}_both_250']].mean(axis=0) for kind in comparison],axis=0)
        summarize(rows,libs,dict(panel=key,n_loci=len(ix),scale='rare_five'),val,den)
save(pd.concat(loci),'site_membership.tsv.gz')
save(pd.DataFrame(rows),'site_effects.tsv')
save(pd.concat(libs),'site_libraries.tsv.gz')
save(pd.DataFrame(normal),'site_normal.tsv.gz')
e=pd.DataFrame(rows)
print(e.query('panel in ["UBC_diff","UBC_mature_both_250","Eomes_promoter"]')[['panel','n_loci','scale','stage','mark','delta','lo','hi']].round(3).to_string(index=False))
ref=pd.read_table(HERE.parent/'lineage/results/chromatin_effects.tsv.gz')
prior=ref.query("subset=='primary' and method=='ratio' and numerator=='UBC_diff' and denominator=='all_distal'").rename(columns={'age':'stage'})
j=e.query("panel=='UBC_diff' and scale=='all_distal'").merge(prior,on=['stage','mark'])
assert len(j)==7 and np.allclose(j.delta_x,j.delta_y,atol=1e-6)
print('All seven prior UBC contrasts reproduced')
