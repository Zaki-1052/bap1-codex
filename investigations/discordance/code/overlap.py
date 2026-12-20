# investigations/discordance/code/overlap.py
"""Distinguish two rare promoter-related observations and their selection opportunities."""
from regions import *
root=R/'investigations/polycomb/results'
q=read(root/'joint_sites_all.tsv.gz')
new=read(root/'acquired_peaks.tsv')
actual=read(root/'raw_adult_site_map30.tsv.gz').query('primary')
assert len(actual)==4752 and actual.gain.sum()==1897
q=q.merge(actual[['landmark','gain']],on='landmark',validate='one_to_one')
assert len(q)==4752
assert len(q)==4752 and q.relative_new.sum()==54
assert set(q.loc[q.relative_new,'landmark'])==set(new.landmark)
g=read(R/'paper/fullpeaks/adult_H3K27me3.bed.gz',header=None,names=KEY+['label'])
z=read(R/'paper/fullpeaks/adult_H2AK119ub.bed.gz',header=None,names=KEY+['label'])
w=pd.read_parquet(TAB/'weights.parquet')
t=pd.read_parquet(TAB/'context_input.parquet')
s=t.query("gain11 & Ub_hi")
out=[]
for group in ['KR','Ac','other','overlap']:
    for source in ['pre','frozen']:
        if source=='pre':
            x=s.loc[s.arm==group]
        else:
            x=t.loc[t.row.isin(w.loc[(w.comparison=='raw_U')&w.group.eq(group),'row'])]
        if not len(x):continue
        assert x.arm.eq(group).all()
        for radius in [0,1000,12500]:
            q['start']=q.center-radius
            q['end']=q.center+radius+1
            hit=overlap_mask(q,x)
            observed=q.relative_new&hit
            eligible=overlap_mask(x,q)
            e=overlap_mask(x,q[q.relative_new])
            other=overlap_mask(x,q[q.gain])
            assert np.all(~e|eligible)
            anyfull=x[KEY].copy()
            anyfull.start-=radius
            anyfull.end+=radius
            fg=overlap_mask(anyfull,g[g.label.eq('up')])
            fu=overlap_mask(anyfull,z[z.label.eq('up')])
            out.append(dict(arm=group,source=source,margin=radius,windows=len(x),qualify=eligible.sum(),near_new=e.sum(),near_increase=other.sum(),
                target_summits=hit.sum(),new_summits=observed.sum(),full_me3_gains=fg.sum(),full_ub_gains=fu.sum()))
v=pd.DataFrame(out)
write(v,TAB/'peak_opportunities.tsv')
print(v.to_string(index=False))
print('supported increases in source counts',q.gain.sum())
