# investigations/ring_dna/healthy.py
"""Use external normal histone profiles for the activity classification on the same summits."""
from interaction import *
BASE=R/'investigations/progression/results'


def healthy(x):
    source=read(BASE/'reference_signal.tsv.gz')
    second=read(BASE/'independent_measurements.tsv.gz')
    sources=source.merge(second,on=['id','panel',*COLUMNS],how='left',validate='1:1')
    key=np.where(x.panel.eq('ring'),x.ring_source_row,x.ub_source_row)
    idx=pd.Index(x.panel+'_'+pd.Series(key).astype(int).astype(str))
    fields=['d4','d8','d14','wt_brd','P21_IP','P21_input','P7_IP','P7_input']
    ref=sources[sources.panel.isin(PANELS)].set_index('id').loc[idx]
    np.testing.assert_array_equal(ref.start,x.center-500)
    np.testing.assert_array_equal(ref.end,x.center+501)
    np.testing.assert_array_equal(ref.chrom,x.chrom)
    print('missing counts',ref[fields].isna().sum().to_dict(),flush=True)
    y=ref[fields].reset_index(drop=True).copy()
    for age in ['P7','P21']:y[age]=np.log2((y[age+'_IP']+.01)/(y[age+'_input']+.01))
    y['P20']=np.log2(y.d14+.05)
    y['P10']=np.log2(y.d4+.05)
    y['P14']=np.log2(y.d8+.05)
    y['Laas']=y.P21-y.P7
    y['Zhao']=y.P20-y.P10
    y['P22_Brd4']=np.log2(y.wt_brd+.05)
    y['P12']=x.near_P12_ac_c
    y['adult']=x.near_adult_ac_c
    return y


def group_sets(x,y):
    for panel in PANELS:
        base=x.panel.eq(panel)&x.ub_direction.eq('gain')
        high=base&x.ring_direction.eq('gain')
        lower=base&x.ring_direction.eq('other')
        for mark in ['P20','P21','P7','P10','P14','P22_Brd4','Laas','Zhao','P12','adult','P21_input']:
            ok=np.isfinite(y[mark])
            hs=high&ok
            ls=lower&ok
            t=y.loc[hs,mark].quantile(.8)
            j=y.loc[ls,mark].quantile(.8)
            for rule,ref in [('fixed',t),('own',j)]:
                score=(hs&y[mark].gt(t))|(ls&y[mark].gt(ref))
                g=[np.flatnonzero(r&s) for r in [hs,ls] for s in [score,~score]]
                assert min(map(len,g))>5,(mark,panel,[len(i) for i in g])
                yield dict(panel=panel,reference=mark,rule=rule,both_cut=t,other_cut=ref),g


def main():
    x=properties()
    r=healthy(x)
    a,y,_,_=read_set()
    np.testing.assert_array_equal(a.center,x.center)
    write(pd.concat([x[['chrom','center','row','panel']],r],axis=1),TAB/'normal_features.tsv.gz',float_format='%.10g')
    all_rows=[];meta=[];profile=[]
    for info,g in group_sets(x,r):
        where={**info,**{f'n{i+1}':len(idx) for i,idx in enumerate(g)}}
        for j,idx in enumerate(g):
            q=x.iloc[idx]
            profile.append(dict(**where,category=['gain_hi','gain_lo','ref_hi','ref_lo'][j],
                   active=int(q.ctrl_ac.sum()),ac_loss=int(q.ac_direction.eq('loss').sum()),
                   young_active=int(q.young_ac.sum()),ac_ctrl=q.near_adult_ac_c.mean(),ac_delta=q.near_adult_ac_d.mean(),
                   ub=q.near_adult_ub_d.mean(),ring=q.near_adult_ring_d.mean(),me3=q.near_adult_me3_d.mean(),
                   raw_earlier=q.q30_near_earlier_batch_d.mean()))
        for width in ['core','flank']:
            v=y[:,REGIONS.index(width)]
            m=np.stack([v[idx].mean(0) for idx in g])
            chrom=chr_uncertainty(x,g,v,'mean')
            for group,row in contrasts(m).items():
                meta.append((dict(**where,group=group,region=width),chrom[group]))
                all_rows.append(row)
    effects=estimates(np.stack(all_rows))
    final=[]
    for i,(label,genome) in enumerate(meta):
        for j,mark in enumerate(FORMAT):
            final.append(dict(**label,mark=mark,**{k:v[i,j] for k,v in effects.items()},
                              **{k:v[j] for k,v in genome.items()},**dict(zip(BIO.sample_id,all_rows[i][:,j]))))
    d=pd.DataFrame(final)
    np.testing.assert_allclose(d.adult,d.adult_genomic,atol=1.e-6)
    write(d,TAB/'normal_effects.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(profile),TAB/'normal_overlap.tsv',float_format='%.10g')
    print(d.query("panel=='ub' and rule=='own' and region=='core' and mark=='total'").pivot(
               index='reference',columns='group',values='adult').round(2).to_string())


if __name__=='__main__':main()
