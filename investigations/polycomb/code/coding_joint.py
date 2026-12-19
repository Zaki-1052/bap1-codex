# investigations/polycomb/code/coding_joint.py
"""How much do K27 methyl states predict one another at whole-gene scale?"""
from coding_contrasts import *
from events import compare
from scipy.stats import rankdata, pearsonr, spearmanr
from scipy.stats import t as student

PRIMARY='coding_map30_depth_main'
MATCHED=[PRIMARY,'coding_map30_TMM_main','coding_unique_depth_main','coding_mono_depth_main',
          'coding_all_depth_main','coding_map30_depth_pair','coding_map30_depth_group',
          'ref_clean_map30_depth_main','ref_raw_map30_depth_main','ref_width_map30_depth_main']
def scores(label):
    fits=read(TAB/f'coding_{label}_models.tsv.gz')
    n=read(TAB/f'coding_{label}_overview.tsv').set_index('model')
    assert fits.groupby('model').id.nunique().eq(n.fitted).all()
    assert not fits.duplicated(['model','id']).any()
    return {k:y.set_index('id')[['logFC','q']].rename(columns={'logFC':label,'q':'q_'+label})
            for k,y in fits.groupby('model')}

def annotation(model):
    if model.startswith('ref_'):
        d=read(TAB/'coding_references.tsv.gz')
        use=d.eligible if model.startswith('ref_clean') else d.reported
    else:
        d=read(TAB/'coding_genes.tsv.gz')
        use=d.eligible
    return d[use].reset_index(drop=True)

def assign(d,data,model):
    t=d.set_index('id')
    for records in data.values():
        if model not in records:continue
        z=records[model]
        assert z.index.isin(t.index).all()
        t=t.join(z,validate='1:1',how='left')
    return t.reset_index()

def interval(theta,drop):
    n=len(drop)
    half=student.ppf(.975,n-1)*np.sqrt((n-1)/n*((drop-drop.mean())**2).sum())
    return theta-half,theta+half

def association(x,y,chrom):
    # Use a single explanatory variable. All outcome predictions for each
    # chromosome use intercepts and slopes learned only on the others.
    x=np.asarray(x,float);y=np.asarray(y,float)
    assert np.isfinite(x+y).all() and x.std()>0 and y.std()>0
    s=pearsonr(x,y).statistic;rho=spearmanr(x,y).statistic
    by=np.unique(chrom)
    dx=[];dy=[];folds=[]
    pred=np.full(len(y),np.nan)
    historical=np.full(len(y),np.nan)
    for c in by:
        q=chrom!=c
        dx.append(pearsonr(x[q],y[q]).statistic)
        dy.append(spearmanr(x[q],y[q]).statistic)
        a=np.column_stack([np.ones(len(x)),x])
        beta=np.linalg.lstsq(a[q],y[q],rcond=None)[0]
        pred[~q]=a[~q]@beta
        historical[~q]=y[q].mean()
        folds.append(dict(held=c,n=(~q).sum(),intercept=beta[0],slope=beta[1],mse=np.mean((y[~q]-pred[~q])**2),
                     baseline_mse=np.mean((y[~q]-historical[~q])**2)))
    assert np.isfinite(pred+historical).all() and len(by)>=5
    low,high=interval(s,np.asarray(dx))
    rlo,rhi=interval(rho,np.asarray(dy))
    performance=1-np.sum((y-pred)**2)/np.sum((y-historical)**2)
    return dict(n=len(x),n_chr=len(by),pearson=s,low=low,high=high,r2=s*s,rho=rho,rho_low=rlo,rho_high=rhi,
          x_median=np.median(x),y_median=np.median(y),opposite=(x*y<0).sum(),same=(x*y>0).sum(),R2cv=performance,
          min_slope=min(a['slope'] for a in folds),max_slope=max(a['slope'] for a in folds)),folds

def release():
    a=scores('me1')
    sources=read(TAB/'h3k27me1_versions.tsv')
    original=sources[(sources.version=='v2')&sources.subset.eq('auto')].iloc[0]
    out=[];detail=[]
    for model in [m for m in MATCHED if m in a]:
        d=assign(annotation(model),{'me1':a},model)
        if model.startswith('ref_'):
            if not model.startswith('ref_clean'):
                assert len(d)==original.n and d.up.sum()==original.up and d.down.sum()==original.down
            groups={'all':d.reported,'nr_only':d.reported&d.nr_only,'with_coding':d.reported&d.coding_member}
        else:groups={'at_least_80pct':d.reported.eq(True)}
        for k,flag in groups.items():
            v=d[flag]
            z=v[v.me1.notna()]
            record,_=association(z.Fold,z.me1,z.chrom.to_numpy())
            metadata=dict(model=model,region=k,n_historical=len(v),n_excluded=v.me1.isna().sum())
            for tail,mask in [('all',np.ones(len(z),bool)),('archived_loss',(z.Fold<0)&(z.FDR<.05)),
                              ('archived_gain',(z.Fold>0)&(z.FDR<.05)),('archived_other',z.FDR>=.05)]:
                value=z[mask]
                detail.append(dict(**metadata,selection=tail,n=len(value),neg=value.me1.lt(0).sum(),pos=value.me1.gt(0).sum(),
                           down=(value.me1.lt(0)&value.q_me1.lt(.05)).sum(),up=(value.me1.gt(0)&value.q_me1.lt(.05)).sum(),
                           old_median=value.Fold.median(),new_median=value.me1.median()))
            out.append({**metadata,**record})
    u=pd.DataFrame(out)
    write(u,TAB/'coding_release_correlations.tsv')
    write(pd.DataFrame(detail),TAB/'coding_release_direction.tsv')
    print(u[['model','region','n','rho','pearson','opposite']].round(4).to_string(index=False),flush=True)

def split_signal(label,d):
    full,s=fixed_data(label)
    y=full[full.scope.eq('coding')&full['mode'].eq('map30')].set_index('id').loc[d.id]
    np.testing.assert_array_equal(y.bp,d.retained_bp)
    a=y[s.key].to_numpy(dtype=float)
    z=np.log2((a+.5)*1e6/s.map30.to_numpy()[None,:])
    assert z.shape==(len(d),8)
    c,m=np.split(z,2,axis=1)
    out={label+'_mean_count':a.mean(axis=1),label+'_mean_delta':(m-c).mean(axis=1)}
    for i,key in enumerate(['A','B']):
        sl=[2*i,2*i+1]
        out[label+'_ctrl_'+key]=c[:,sl].mean(axis=1)
        out[label+'_delta_'+key]=(m-c)[:,sl].mean(axis=1)
    return out

def rates(d,predictor,outcome,q,scope):
    x=d[d[predictor].notna()&d[outcome].notna()].reset_index(drop=True)
    lo,hi=np.quantile(x[predictor],[.25,.75])
    z=x[(x[predictor]<=lo)|(x[predictor]>=hi)].reset_index(drop=True)
    case=z[predictor]<=lo
    threshold=z[q].notna()
    for label,event in [('positive',z[outcome].gt(0)),('negative',z[outcome].lt(0)),('above_half',z[outcome].gt(.5)),
            ('below_half',z[outcome].lt(-.5)),('gain',z[outcome].gt(0)&z[q].lt(.05)),
            ('loss',z[outcome].lt(0)&z[q].lt(.05))]:
        v=compare(z,case,event,label,scope)
        if min(v['events_case'],v['events_other'])==0:v['rr_lo']=v['rr_hi']=np.nan
        yield dict(predictor=predictor,outcome=outcome,fitted=len(x),lower_cut=lo,upper_cut=hi,
                   lower_effect=z.loc[case,outcome].mean(),upper_effect=z.loc[~case,outcome].mean(),
                   n_q_lower=(case&threshold).sum(),n_q_upper=(~case&threshold).sum(),**v)

def joint():
    data={k:scores(k) for k in ['me1','adult','early']}
    rows=[];splits=[];events=[]
    for model in MATCHED:
        d=assign(annotation(model),data,model)
        if model.startswith('ref_'):
            groups={'all':np.ones(len(d),bool),'coding':d.coding_member,'nr_only':d.nr_only}
        else:
            groups=populations(d)
            groups={a:b for a,b in groups.items() if a not in ['long_expressed_effect_down','long_expressed_effect_up','long_expressed_unresolved','long_expressed_middle']}
            if model!=PRIMARY:groups={k:groups[k] for k in ['all','expressed','long_expressed','in701']}
        tests=[('me1','adult')]
        if model==PRIMARY:
            for mark in ['me1','adult','early']:
                for col,y in split_signal(mark,d).items():d[col]=y
            write(d,TAB/'coding_methyl_forms.tsv.gz')
            tests+=[('me1_delta_A','me1_delta_B'),('adult_delta_A','adult_delta_B'),('early_delta_A','early_delta_B'),
                    ('me1_delta_A','adult_delta_B'),('me1_delta_B','adult_delta_A'),('early','adult'),
                    ('early','me1'),('me1','adult_lfc'),('adult','adult_lfc'),('me1','interaction_lfc'),('adult','interaction_lfc')]
        for scope,used in groups.items():
            g=d[used]
            for left,right in tests:
                # Only use RNA where both annotations have a matched protein-coding span.
                q=g[g.paired_rna] if right.endswith('_lfc') else g
                z=q.dropna(subset=[left,right])
                if len(z)<100:raise ValueError(('supported genes',scope,left,right,len(z)))
                info=dict(model=model,group=scope,predictor=left,outcome=right,n_input=len(q))
                stats,folds=association(z[left],z[right],z.chrom.to_numpy())
                rows.append(dict(**info,**stats))
                splits.extend([{**info,**fold} for fold in folds])
            if model==PRIMARY and scope in ['all','expressed','long_expressed','in701']:
                for pair in [('me1','adult','q_adult'),('me1_delta_A','adult','q_adult'),('me1_delta_B','adult','q_adult')]:
                    events.extend(rates(g,*pair,scope))
            if model=='ref_raw_map30_depth_main' and scope in ['all','coding']:
                events.extend(rates(g,'me1','adult','q_adult','historical_'+scope))
        print(model,len(rows),flush=True)
    table=pd.DataFrame(rows)
    write(table,TAB/'coding_methyl_associations.tsv')
    write(pd.DataFrame(splits),TAB/'coding_methyl_omissions.tsv.gz')
    write(pd.DataFrame(events),TAB/'coding_methyl_rates.tsv')
    show=table[table.model.isin([PRIMARY,'ref_raw_map30_depth_main'])&table.group.isin(['all','expressed','long_expressed','in701'])]
    print(show[['model','group','predictor','outcome','n','pearson','r2','rho','rho_low','rho_high','R2cv']].round(4).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('command',choices=['release','joint'])
    if p.parse_args().command=='release':release()
    else:joint()
