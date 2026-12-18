# reviews/cell_identity/check.py
"""Recover the adult Eomes RNA contribution and local molecular estimates from independent source queries."""
from common import *
import contextlib
import pyBigWig
base=R/'investigations/cell_identity/results'
target=Path(__file__).resolve().parent
x=read(base/'cluster_umi.tsv.gz',index_col=0).loc['Eomes']
d=read(base/'cluster_det.tsv.gz',index_col=0).loc['Eomes']
count=read(base/'kozareva_groups.tsv').groupby('cluster')[['n_nuclei','umi']].sum()
p=pd.DataFrame(dict(total=x,detected=d,n=count.n_nuclei,umi=count.umi))
p['fraction_of_Eomes']=p.total/p.total.sum()
p['CPM']=p.total/p.umi*1e6
assert p.notna().all().all() and (p.total>=p.detected).all()
assert p.total.sum()==15579 and p.loc['Granule','total']==14496 and p.loc['UBC','total']==763
cd=read(base/'codetection.tsv')
for label in ['Granule','UBC']:
    m=cd[cd.label==label]
    assert m.eomes.sum()==p.loc[label,'total'] and m.n.sum()==p.loc[label,'n']
    assert m.loc[m.positive,'n'].sum()==p.loc[label,'detected']
print(p.loc[['Granule','UBC']])
print('UBC-only depletion log2 lower limit',np.log2(1-p.loc['UBC','fraction_of_Eomes']))
write(p.reset_index(),target/'rna_sources.tsv')
rna=read(base/'adult_features.tsv')
assert len(rna)==14 and rna['sample'].is_unique
print(rna.groupby('condition')[['sense','spliced','CDS','outside_antisense']].sum())
assert np.array_equal(rna.groupby('condition').spliced.sum().values,[392,158])
sites=read(base/'cg_local_samples.tsv')
assert set(sites.loc[sites.start.isna(),'region'])=={'upstream_minus_interior','downstream_nonoverlap_minus_interior'}
ref=sites.loc[sites.start.notna(),['region','start','end','ncg']].drop_duplicates()
assert (ref[['start','end','ncg']]%1==0).all().all()
ref=ref.astype({'start':int,'end':int,'ncg':int})
assert ref.region.is_unique
m=read(R/'manifests/evoc_samples.tsv')
recovered=[]
with contextlib.ExitStack() as ctx:
    b=[ctx.enter_context(pyBigWig.open(str(P/f))) for f in m[['mc','hmc']].to_numpy().ravel()]
    for u in ref.itertuples():
        vals=np.stack([bw.values('chr9',u.start,u.end,numpy=True) for bw in b],axis=1)
        keep=vals[np.all(np.isfinite(vals),axis=1)]
        assert len(keep)==u.ncg
        levels=keep.astype(float).mean(axis=0).reshape(len(m),2)*100
        est=np.column_stack([levels,levels.sum(axis=1)])
        for j,row in enumerate(m.itertuples()):
            for k,mark in enumerate(['mc','hmc','total']):
                recovered.append(dict(region=u.region,sample_id=row.sample_id,mark=mark,original_bw=est[j,k]))
direct=pd.DataFrame(recovered)
wide=direct.pivot(index=['sample_id','mark'],columns='region',values='original_bw')
for section in ['upstream','downstream_nonoverlap']:
    wide[section+'_minus_interior']=wide[section]-wide.interior
cmp=sites.merge(wide.stack().rename('original_bw').reset_index(),validate='one_to_one')
assert len(sites)==len(cmp)
print('DNA library values',len(cmp),'largest error',np.max(np.abs(cmp.value-cmp.original_bw)))
np.testing.assert_allclose(cmp.value,cmp.original_bw,atol=1.e-5,rtol=2.e-6)
write(cmp,target/'dna.tsv.gz',float_format='%.10g')
v=cmp.groupby(['region','stage','mark','condition']).original_bw.mean().unstack()
print((v.mutant-v.control).unstack().round(3))

h=read(base/'locus_libraries.tsv.gz')
g=read(base/'ring_libraries.tsv')
z=pd.concat([h[h.region=='promoter'],g[g.region=='promoter']],ignore_index=True)
z=z.drop_duplicates(['track','start','end'])
z=z.merge(read(R/'manifests/chromatin_tracks.tsv')[['track','path']],on='track',how='left',validate='many_to_one')
assert z.path.notna().all()
measurements=[]
for u in z.itertuples():
    with pyBigWig.open(str(u.path)) as bw:
        measurements.append(bw.stats('chr9',u.start,u.end,type='mean',exact=True)[0])
z['exact']=measurements
print('chromatin values',len(z),'largest absolute error',np.max(np.abs(z.exact-z.signal)))
np.testing.assert_allclose(z.exact,z.signal,rtol=1.e-6,atol=1.e-5)
write(z[['track','stage','mark','condition','start','end','signal','exact']],target/'promoter.tsv')
q=z[z.mark.isin(['ring','ub','atac','ac','me3'])].copy()
q['raw_log2']=np.log2(q.exact)
assert np.isfinite(q.raw_log2).all()
t=q.groupby(['stage','mark','condition']).raw_log2.mean().unstack()
print((t.mut-t.ctrl).unstack().round(3))
