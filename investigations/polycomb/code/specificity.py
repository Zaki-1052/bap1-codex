# investigations/polycomb/code/specificity.py
"""Challenge H3K36me3 interpretations using expressed gene bodies and RNA-poor H3K27me3 peaks.

A nonnegative additive profile model is a sensitivity calculation, not a measured cross-reactivity correction.
"""
from specificity_panel import *

def values(df,mark,gt):
    return df[tracknames(mark,gt)].to_numpy(float)

def summary(z):
    table=[]
    for mark in PRIMARY_MARKS:
        x=values(z,mark,'ctrl')
        y=values(z,mark,'mut')
        table.append(pd.DataFrame({mark+'_c':x.mean(axis=1),mark+'_m':y.mean(axis=1),mark+'_d':y.mean(axis=1)-x.mean(axis=1),
                 mark+'_logd':np.log2(1+y).mean(axis=1)-np.log2(1+x).mean(axis=1)}))
    return pd.concat(table,axis=1)

def class_genes(g):
    a=g[g.part=='TSS'].set_index('landmark',verify_integrity=True)
    high=a.wb_ctrl.ge(1000)
    low=a.wb_ctrl.le(25)
    missing=a.wb_ctrl.isna()
    # Genes omitted from one workbook are not assumed silent.
    quiet=missing&a.te_base.isna()&a.n_read_max.eq(0)
    groups={'high_alone':high&a.alone,'low_alone':low&a.alone,
            'high':high,'low':low,'missing':missing,'quiet':quiet}
    return {k:a.index[u] for k,u in groups.items()}

def gene_tests(g):
    groups=class_genes(g)
    rows=[];stats=[]
    for mark in ['k36me3','k36me2','me3','k4','ac','ring']:
        for gt in ['ctrl','mut']:
            names=tracknames(mark,gt)
            for k,ids in groups.items():
                z=g[g.landmark.isin(ids)]
                assert len(z)>0
                for p,u in z.groupby('part'):
                    assert len(u)==len(ids)
                    x=u[names]
                    rows.extend([[k,mark,gt,p,len(u),s,x[s].mean(),x[s].median()] for s in names])
            z=g[g.part.str.startswith('body')].groupby('landmark')[names].mean()
            t=g[g.part=='TSS'].set_index('landmark').loc[z.index]
            r=g[g.part=='body10'].set_index('landmark').loc[z.index]
            f=g[g.part=='body1'].set_index('landmark').loc[z.index]
            for s in names:
                a=t['wb_'+gt].notna()
                rho=st.spearmanr(t.loc[a,'wb_'+gt],z.loc[a,s]).statistic
                y=t.index.isin(groups['high_alone'])
                stats.append([mark,gt,s,a.sum(),rho,y.sum(),z.loc[y,s].mean(),t.loc[y,s].mean(),
                          r.loc[y,s].mean(),f.loc[y,s].mean(),(r.loc[y,s]>f.loc[y,s]).sum()])
    tab=pd.DataFrame(rows,columns=['cohort','mark','gt','part','n','track','avg','median'])
    write(tab,TAB/'specificity_profiles.tsv')
    q=pd.DataFrame(stats,columns=['mark','gt','track','n_expression','rho_expression','n_high','body','TSS','last10','first10','last_greater'])
    write(q,TAB/'specificity_gene_checks.tsv')
    print('expression/gene-body checks')
    print(q.groupby(['mark','gt'])[['rho_expression','body','TSS','last10','first10','last_greater']].mean().round(3).to_string())
    return groups

def group_sites():
    p=read(TAB/'joint_sites_all.tsv.gz')
    p["held"]=p.chrom.isin(HOLDOUT)
    ids=p.landmark.str.replace('ub_','',regex=False).astype(int)
    raw=fetch('ub','local',columns=['row',*NAMES]).set_index('row').loc[ids].reset_index(drop=True)
    d=pd.concat([p[['landmark','chrom','center','relative_new','cross','early','k36','ref_mut','ref_ctrl','held']],raw],axis=1)
    r=read(TAB/'ring_events.tsv').set_index('landmark')
    for name in ['ring_gain','reproducible']:
        d[name]=r.reindex(p.landmark)[name].eq(True).to_numpy()
    d['tag']='other'
    d.loc[d.reproducible&~d.relative_new,'tag']='ring_only'
    d.loc[~d.reproducible&d.relative_new,'tag']='new_only'
    d.loc[d.reproducible&d.relative_new,'tag']='both'
    assert d.tag.eq('both').sum()==17 and d.tag.eq('new_only').sum()==37 and d.tag.eq('ring_only').sum()==36
    out=summary(d)
    np.testing.assert_allclose(out.me3_logd,p.me3_d,rtol=1e-5,atol=1e-6)
    np.testing.assert_allclose(out.k36me2_logd,p.k36me2_d,rtol=1e-5,atol=1e-6)
    return pd.concat([d,out],axis=1)

def witnesses(q):
    sel=(q.alone&~q.normal_ac&~q.epi_ac&~q.epi_ac_mut)
    return {'all':np.ones(len(q),dtype=bool),'noncoding_quiet':sel,
            'quiet_14':sel&q.n_read_max.le(14),'quiet_zero':sel&q.n_read_max.eq(0),
            'quiet_zero_p60':sel&q.n_read_max.eq(0)&q.also_P60&~q.P12_ac}

def quiet_checks(q):
    controls=witnesses(q)
    q=pd.concat([q,summary(q)],axis=1)
    corr=[];grad=[]
    for name,choose in controls.items():
        x=q[choose]
        for stage in ['c','m','d','logd']:
            u=x['k36me3_'+stage]
            for mark in PRIMARY_MARKS[1:]:
                v=x[mark+'_'+stage]
                corr.append([name,len(x),mark,stage,st.spearmanr(u,v).statistic,st.pearsonr(u,v).statistic])
        for cond,t in [('ctrl','c'),('mut','m')]:
            y=values(x,'me3',cond)
            a=values(x,'k36me3',cond)
            for first,other in [(0,2),(2,0)]:
                score=y[:,first:first+2].mean(axis=1)
                cut=np.quantile(score,np.arange(0.1,1,.1))
                groups=np.searchsorted(cut,score)+1
                for k in range(1,11):
                    include=groups==k
                    if not include.any():continue
                    h=np.mean(y[include,other:other+2]);v=np.mean(a[include])
                    grad.append([name,cond,first,k,include.sum(),score[include].mean(),h,v,v/h if h>0 else np.nan])
    r=pd.DataFrame(corr,columns=['set','n','mark','stat','rho','r'])
    write(r,TAB/'specificity_quiet_corr.tsv')
    out=pd.DataFrame(grad,columns=['set','condition','selection_half','decile','n','selected_me3','held_me3','k36me3','ratio'])
    write(out,TAB/'specificity_quiet_gradient.tsv')
    print(r[(r['set']=='quiet_zero')&r.mark.isin(['me3','ub','ring','k36me2'])].round(3).to_string(index=False))
    print(out.query("condition=='mut' and selection_half==0 and set=='quiet_zero'").round(3).to_string(index=False))

def test_admixture(g,q,d,groups):
    # The sensitivity assumes equal active-gene reference levels between genotypes, or,
    # separately, the lab's native between-library normalization. No absolute abundance claim.
    true=g[g.landmark.isin(groups['high_alone'])&g.part.str.startswith('body')]
    assert len(true)>1000
    alpha=[];bounds=[];detail=[]
    h=d.tag.eq('both')
    cases={'both':h,'both_no_chr9':h&d.chrom.ne('chr9'),'other_new':d.tag.eq('new_only'),
           'other_ring':d.tag.eq('ring_only'),'rest':d.tag.eq('other'),'all_new':d.relative_new,
           'high_absolute':d.ref_mut.ge(1.)}
    # Remove all 4 kb neighborhoods around the primary sites from the negative-reference population.
    q=q[~overlap_mask(q,center_window(d,4001))].reset_index(drop=True)
    for group,take in witnesses(q).items():
        z=q[take].copy()
        for half in [0,2]:
            # Selection and signal use disjoint H3K27me3 libraries. K36 has separate libraries in both arms.
            other=2-half
            selected=values(z,'me3','mut')[:,half:half+2].mean(axis=1)
            for quant in [0,.5,.8,.9]:
                cut=np.quantile(selected,quant)
                quiet=z[selected>=cut]
                assert len(quiet)>=20
                h_ref=values(quiet,'me3','mut')[:,other:other+2].mean()
                h_ref_c=values(quiet,'me3','ctrl')[:,other:other+2].mean()
                xref=values(quiet,'k36me3','mut').mean(axis=0)
                xref_c=values(quiet,'k36me3','ctrl').mean(axis=0)
                assert min(h_ref,h_ref_c,xref.min(),xref_c.min())>0
                alpha.append([group,half,quant,len(quiet),h_ref_c,h_ref,xref_c.mean(),xref.mean(),xref.mean()/h_ref])
                for mode in ['genes','native']:
                    if mode=='genes':
                        nc=values(true,'k36me3','ctrl').mean(axis=0)
                        nm=values(true,'k36me3','mut').mean(axis=0)
                    else:nc=nm=np.ones(6)
                    for name,keep in cases.items():
                        a=d[keep]
                        x=values(a,'k36me3','mut').mean(axis=0)/nm
                        y=values(a,'k36me3','ctrl').mean(axis=0)/nc
                        h0=values(a,'me3','ctrl')[:,other:other+2].mean()
                        h1=values(a,'me3','mut')[:,other:other+2].mean()
                        # X = T + alpha*H, T>=0. A quiet reference can overestimate the contribution
                        # at a test locus. Allow no off-target component in controls for a severe check.
                        worst=xref/nm*(h1/h_ref)
                        expected=(h1-h0)/h_ref*xref/nm
                        observed=x-y
                        diff=observed-worst
                        lower=diff.mean()-st.t.ppf(.975,5)*diff.std(ddof=1)/np.sqrt(6)
                        upper=2*diff.mean()-lower
                        bounds.append([group,half,quant,mode,name,len(a),len(quiet),x.mean(),y.mean(),h1,h0,observed.mean(),worst.mean(),expected.mean(),
                                       diff.mean(),lower,upper,int((diff>0).sum())])
                        if group=='quiet_zero' and quant==.8 and name=='both' and mode=='genes':
                            for idx,(m,c,v) in enumerate(zip(x,y,worst)):
                                detail.append([half,idx+1,m,c,v,m-c,m-c-v])
    write(pd.DataFrame(alpha,columns=['reference','select','quantile','n','hc','hm','xc','xm','max_alpha']),TAB/'specificity_reference.tsv')
    write(pd.DataFrame(detail,columns=['select','pair','xm','xc','worst','observed','remaining']),TAB/'specificity_pairs.tsv')
    z=pd.DataFrame(bounds,columns=['reference','select','quantile','scale','group','n','n_ref','xm','xc','hm','hc','observed','worst','constant','remaining','low','high','positive_pairs'])
    write(z,TAB/'specificity_admixture.tsv.gz')
    print(z.query("reference=='quiet_zero' and quantile==.8 and scale=='genes'").round(4).to_string(index=False))
    s=d[d.tag.ne('other')][['landmark','chrom','center','tag','me3_c','me3_m','me3_d','k36me3_c','k36me3_m','k36me3_d','k36me3_logd','k36me2_logd','ac_logd','ub_logd','ring_logd']]
    write(s,TAB/'specificity_site_effects.tsv')

def main():
    a=pd.read_parquet(FOLDER/'regions.parquet',use_threads=False)
    g=a[a.region=='gene'].copy()
    q=a[a.region=='reference'].copy().reset_index(drop=True)
    for key in ["normal_ac","epi_ac","epi_ac_mut","also_P60","P12_ac","alone"]:
        assert q[key].notna().all() and set(q[key].unique())<={True,False}
        q[key]=q[key].astype(bool)
    groups=gene_tests(g)
    quiet_checks(q)
    d=group_sites()
    test_admixture(g,q,d,groups)
if __name__=='__main__':main()
