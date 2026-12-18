# investigations/cell_identity/ambient.py
"""Test co-detection of high-specificity markers in Eomes-positive atlas nuclei."""
from reference import *

m=pd.read_table(KOZ)
keys=np.loadtxt(TMP/'key',dtype=int)
df=pd.read_table(TMP/'cells',sep=' ',header=None,names=['gene','ix','umi'])
assert df.ix.between(1,len(keys)).all() and not df.duplicated(['gene','ix']).any()
u=df.pivot(index='ix',columns='gene',values='umi').reindex(1+np.arange(len(keys))).fillna(0).astype(int).reset_index(drop=True)
x=m.iloc[keys].reset_index(drop=True)
v=u.groupby(x.cluster).sum()
det=u.gt(0).groupby(x.cluster).sum()
for name,frame in [('det',det),('umi',v)]:
    a=pd.read_table(OUT/f'cluster_{name}.tsv.gz',index_col=0).T
    pd.testing.assert_frame_equal(a.loc[frame.index,frame.columns],frame,check_names=False)
print('Independent targeted pass reproduces full UMI and detection summaries')
markers=u.columns.difference(['Eomes','Gabra6','Hcrtr2'])
assert len(markers)==6
print('UBC markers',markers.to_list())
x=x[['mouse','region','cluster','sub']].assign(eomes=u.Eomes,positive=u.Eomes.gt(0),gabra6=u.Gabra6.gt(0),
        n_marker=u[markers].gt(0).sum(axis=1),marker_u=u[markers].sum(axis=1))
x['label']=x.cluster.where(x.cluster.isin(['Granule','UBC']),'other')
x['any_marker']=x.n_marker.gt(0)
x['two_markers']=x.n_marker.ge(2)
x['eomes_clean']=x.eomes.where(~x.any_marker,0)
x['both']=x.eomes.where(~x.any_marker&x.gabra6,0)
def summarize(keys):
    g=x.groupby(keys).agg(n=('positive','size'),eomes=('eomes','sum'),gabra6=('gabra6','sum'),
        any=('any_marker','sum'),two=('two_markers','sum'),markers=('marker_u','sum'),
        eomes_no_marker=('eomes_clean','sum'),eomes_no_marker_gabra6=('both','sum')).reset_index()
    return g
summary=summarize(['label','positive'])
print(summary.to_string(index=False))
save(summary,'codetection.tsv')
s=summarize(['mouse','region','label','positive'])
save(s,'codetection_by_sample.tsv')
for group in ['Granule','UBC']:
    print(group,s.loc[s.label.eq(group)&s.positive].groupby('mouse').sum(numeric_only=True).to_string())
save(summarize(['sub','positive']),'codetection_by_subtype.tsv')

# Composition-preserving carryover model. Attribute *all* six-marker UMIs
# in granule nuclei to UBC contamination. If relative representation is
# constant, the UBC Eomes/marker ratio bounds the corresponding Eomes signal.
from scipy.stats import spearmanr
groups=['mouse','region']
r=pd.read_table(OUT/'by_mouse_region.tsv')
r['marker']=s.loc[s.label.eq('Granule')].groupby(groups).markers.sum().reindex(pd.MultiIndex.from_frame(r[groups])).to_numpy()
r['marker_cpm']=r.marker/r.g_umi*1e6
r['eomes_ubc_cpm']=r.u_umis/(r.g_umi+r.o_umi+r.u_umi)*1e6
save(r,'ambient_regions.tsv')
print('descriptive Spearman across 47 dissection groups')
for k in ['ubc_freq','marker_cpm','eomes_ubc_cpm']:
    print(k,spearmanr(r.g_cpm,r[k]).statistic)
for lab in ['UBC','Granule']:
    q=summary.query('label==@lab')
    print(lab,q.eomes.sum(),q.markers.sum(),q.eomes.sum()/q.markers.sum())
a=summary.query("label=='UBC'")
b=summary.query("label=='Granule'")
limit=a.eomes.sum()/a.markers.sum()*b.markers.sum()/b.eomes.sum()
print('maximum fraction of GC Eomes explained by proportional UBC carryover',limit)
assert 0<limit<1
