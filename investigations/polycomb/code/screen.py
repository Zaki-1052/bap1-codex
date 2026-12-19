# investigations/polycomb/code/screen.py
"""Exploratory H3K27me3 screen restricted to training chromosomes."""
from neighborhood import *
def training(window='local'):
    q=read_panel(window=window)
    assert not q.held.any()
    return q

def common(q):
    return (q.direction=='gain') & q.epi_ac

def groups(q):
    active=common(q)
    return {'all_gain':q.direction=='gain','gain_ac':active,'gain_ac_loss':active&q.ac_loss,
            'gain_ac_no_me3':active&~q.epi_me3,'gain_ac_distal':active&(q.tss_dist>2000)&~q.cgi,
            'gain_ac_promoter':active&(q.tss_dist<=2000),'gain_paper':q.direction.eq('gain')&q.normal_ac,
            'gain_external':q.direction.eq('gain')&q.ext_ac_P60.eq(2),
            'ac_other':q.direction.eq('other')&q.epi_ac,'ac_loss':q.direction.eq('loss')&q.epi_ac,
            'no_ac_gain':q.direction.eq('gain')&~q.epi_ac,
            'active_enh_gain':q.direction.eq('gain')&q.wt_active_enh,
            'active_prom_gain':q.direction.eq('gain')&q.wt_active_prom}

def summary(d):
    x=d.me3_d
    return dict(n=len(d),pos=int((x>0).sum()),bothpos=int(((d.me3_a_d>0)&(d.me3_b_d>0)).sum()),
                above1=int((x>1).sum()),below_n1=int((x< -1).sum()),me3call=int(d.me3_gain.sum()),
                no_me3_hist=int((~d.epi_me3).sum()),consensus_new=int((~d.epi_me3&d.epi_me3_mut).sum()),
                consensus_staylow=int((~d.epi_me3&~d.epi_me3_mut).sum()),control=d.me3_c.mean(),
                mutant=d.me3_m.mean(),mean=x.mean(),median=x.median(),p10=x.quantile(.1),p90=x.quantile(.9),
                split_r=st.pearsonr(d.me3_a_d,d.me3_b_d).statistic,
                split_rho=st.spearmanr(d.me3_a_d,d.me3_b_d).statistic)

def rank_features(d,dep):
    depvar=d[dep].to_numpy()
    for name in d.columns:
        if not pd.api.types.is_numeric_dtype(d[name]):continue
        x=d[name].to_numpy(float)
        ok=np.isfinite(x)&np.isfinite(depvar)
        if ok.sum()<25 or np.std(x[ok])==0:continue
        y=depvar[ok];x=x[ok]
        p10,p90=np.quantile(x,[.1,.9])
        yield dict(feature=name,target=dep,n=ok.sum(),rho=st.spearmanr(x,y).statistic,r=st.pearsonr(x,y).statistic,
                   p10=p10,p90=p90,nlo=int((x<=p10).sum()),nhi=int((x>=p90).sum()),
                   meanlo=float(y[x<=p10].mean()),meanhi=float(y[x>=p90].mean()))

def distance(q):
    out=[]
    cols=['me3_a_d','me3_b_d','me3_d','me3_c','e_me3_c','ub_d','ac_d','atac_d','k36me2_c','k36me3_c','sum_d','hmc_d']
    for a,b in RINGS:
        v=plus_ring(q,a,b,fields=cols)
        for name,mask in groups(v).items():
            d=v[mask&v.f_adequate]
            for local,remote in [('me3_d',k) for k in cols]+[('me3_a_d','me3_b_d'),('me3_b_d','me3_a_d'),
                                                               ('ub_d','ub_d'),('ac_d','ac_d'),('atac_d','atac_d')]:
                z=d[[local,'f_'+remote]].dropna().to_numpy()
                out.append(dict(a=a,b=b,group=name,local=local,remote=remote,n=len(z),r=st.pearsonr(*z.T).statistic,
                                rho=st.spearmanr(*z.T).statistic))
    return pd.DataFrame(out)

def main():
    records=[]
    for window in ['core','near','local','body']:
        q=training(window)
        for name,mask in groups(q).items():
            records.append(dict(window=window,group=name,**summary(q[mask])))
    t=pd.DataFrame(records)
    write(t,TAB/'screen_members.tsv')
    print(t.loc[t.window=='local'].round(3).to_string(index=False))
    q=training()
    q=plus_ring(q,fields=["left_tiles","right_tiles","nref","ncg",*[k for k in q if k.endswith(('_d','_c','_m')) and not k.startswith(('pc_','e_pc_','rna_'))]])
    d=q[common(q)&q.f_adequate].copy()
    print("eligible",len(d))
    ranks=[]
    for group,mask in {'all':d.eligible,'ac_loss':d.ac_loss,'no_me3':~d.epi_me3,
                       'distal':(d.tss_dist>2000)&~d.cgi,'promoter':(d.tss_dist<=2000)}.items():
        z=d[mask].copy()
        z['focal_d']=z.me3_d-z.f_me3_d
        for dep in ['me3_d','me3_ld','me3_a_d','focal_d']:
            r=pd.DataFrame(rank_features(z,dep)).assign(group=group)
            ranks.append(r)
    rank=pd.concat(ranks,ignore_index=True)
    write(rank,TAB/'screen_associations.tsv')
    for name in ['all','ac_loss','no_me3','distal','promoter']:
        z=rank.loc[rank.target.eq('me3_d')&rank.group.eq(name)&~rank.feature.str.contains('(^me3|^f_me3|_me3_mut|historic|focal_d|^e_me3_gain)')]
        print(name,z.loc[z.rho.abs().nlargest(16).index,['feature','n','rho','r','meanlo','meanhi']].round(3).to_string(index=False))
    dist=distance(training())
    write(dist,TAB/'screen_distance.tsv')
    print(dist[(dist.group=='gain_ac')&(dist.local=='me3_d')].pivot(index=['a','b'],columns='remote',values='rho').round(3))
    write(d[['landmark','chrom','center','Fold','me3_d','me3_a_d','me3_b_d','f_me3_a_d','f_me3_b_d','epi_me3',
            'epi_me3_mut','nref','tss_dist','ac_d','ub_d','pc_d','k36me2_c','k36me3_c','sum_d','hmc_d','rna_cov_change']],
          TAB/'screen_traces.tsv.gz',float_format='%.7g')
if __name__=='__main__':
    main()
