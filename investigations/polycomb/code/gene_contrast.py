# investigations/polycomb/code/gene_contrast.py
"""Estimate direct local-versus-promoter effects in identical genes, plus descriptive RNA frequencies."""
from gene_locations import *
from events import compare as relative_frequency

def frequencies(d,source):
    # Disjoint illustrative assignment also used in the paired site comparison.
    m=source['k36me2']
    score=(m[:,1,[1,4]]-m[:,0,[1,4]]).mean(axis=1)
    check=(m[:,1,[0,3]]-m[:,0,[0,3]]).mean(axis=1)
    a,b=np.quantile(score,[.25,.75])
    x=d[['landmark','chrom','center','id10','name','early_start']].copy()
    x['selected']=score;x['held']=check
    x['quarter']=np.where(score<=a,'lower',np.where(score>=b,'upper','middle'))
    x['local_K27']=d.me3_d;x['local_ub']=d.ub_d;x['local_ac']=d.ac_d
    rows=[]
    for time in ARN:
        f='log2_'+time
        r='padj_'+time
        x[f]=d[f];x[r]=d[r]
        for label,q in x.groupby('quarter'):
            v=q[f]
            hit=q[r].lt(.05)
            rows.append(dict(stage=time,quarter=label,n=len(v),n_tested=q[r].notna().sum(),
                 n_fdr_available=q[r].notna().sum(),negative=v.lt(0).sum(),positive=v.gt(0).sum(),
                 below_half=v.lt(-.5).sum(),above_half=v.gt(.5).sum(),negative_call=(hit&v.lt(0)).sum(),
                 positive_call=(hit&v.gt(0)).sum(),n_zero=v.eq(0).sum(),mean=v.mean(),median=v.median(),q10=v.quantile(.1),q90=v.quantile(.9),
                 chosen=q.selected.mean(),held=q.held.mean()))
    calls=[]
    q=x[x.quarter!='middle'].reset_index(drop=True)
    for time in ARN:
        f='log2_'+time;r='padj_'+time
        for name,flag in {'negative':q[f]<0,'below_half':q[f]<-.5,'negative_call':(q[f]<0)&(q[r]<.05),
                          'positive':q[f]>0,'above_half':q[f]>.5,'positive_call':(q[f]>0)&(q[r]<.05)}.items():
            row=relative_frequency(q,q.quarter.eq('upper'),flag,name,time)
            if row['events_case']==0 or row['events_other']==0:row['rr_lo']=row['rr_hi']=np.nan
            calls.append(row)
    write(pd.DataFrame(calls),TAB/'gene_illustration_rates.tsv')
    write(x,TAB/'gene_illustration.tsv.gz')
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    write(pd.DataFrame(rows),TAB/'gene_illustration_counts.tsv')

def loc_values(x,p,w,draws):
    h,l=w.T
    nh=draws(h[:,None]);nl=draws(l[:,None])
    parts={};values={};tracks=[]
    for region in ['local','interior','tss']:
        for mark in ['me3','ac','ub','k36me2','atac','z']:
            cols=column_keys('adult',mark)
            y=p[region][cols].to_numpy(float)
            H=h@y;L=l@y;upper=draws(h[:,None]*y)/nh;lower=draws(l[:,None]*y)/nl
            v=np.log2(H/L);boot=np.log2(upper/lower)
            assert np.isfinite(boot).all()
            parts[region,mark]=v;values[region,mark]=boot
            for i,c in enumerate(cols):
                tracks.append(dict(region=region,assay=mark,track=c,condition='ctrl' if i<len(cols)//2 else 'mut',
                                   upper=H[i],lower=L[i],ratio=v[i]))
    out=[]
    for region,mark in parts:
        score=parts[region,mark];q=values[region,mark]
        e=effect(score,q)
        u=effect(parts['local',mark]-score,values['local',mark]-q)
        out.append(dict(area=region,assay=mark,**e,**{'local_minus_'+k:v for k,v in u.items()}))
    return out,tracks

def rna_values(x,raw,meta,w,draws):
    h,l=w.T
    nh=draws(h[:,None]);nl=draws(l[:,None])
    z={'early':x.log2_early_genotype.to_numpy(),'adult':x.log2_adult_genotype.to_numpy(),
       'adult_minus_early':x.log2_genotype_age_interaction.to_numpy()}
    for label,val in list(z.items()):
        z[label+'_negative']=(val<0).astype(float)
        z[label+'_below_half']=(val<-.5).astype(float)
    rows=[]
    for key,v in z.items():
        a=draws((h*v)[:,None])/nh
        b=draws((l*v)[:,None])/nl
        rows.append(dict(measure=key,upper=h@v,lower=l@v,difference=(h-l)@v,chr_low=np.quantile(a-b,.025),chr_high=np.quantile(a-b,.975)))
    val=(h-l)@np.log2(1+raw)
    fitted=linear(val,meta)
    return rows,fitted,val

def run():
    d,raw,meta,profiles,masks=prepare()
    frequencies(d,assay_panels(d))
    use=masks['tss']&masks['interior']
    x=d[use].reset_index(drop=True);raw=raw[use]
    p={k:z.loc[use].reset_index(drop=True) for k,z in profiles.items()}
    prev=read(TAB/'timing_gene_weights.tsv.gz').query("contrast=='expressed'").set_index('landmark').loc[x.landmark]
    w0=prev[['w_high','w_low']].to_numpy();w0/=w0.sum(axis=0)
    analyses={'projection':w0}
    q=read(TAB/'gene_rematch_weights.tsv.gz')
    for label,u in q.groupby('contrast'):
        zz=u.set_index('landmark').loc[x.landmark]
        assert zz.id10.to_list()==x.id10.to_list()
        analyses[label]=zz[['w_high','w_low']].to_numpy()
    fn=chromosome_draws(x.chrom.to_numpy())
    loc=[];lib=[];rna=[];rna_fit=[];wted=[];sample={}
    for label,w in analyses.items():
        np.testing.assert_allclose(w.sum(axis=0),[1,1])
        a,b=loc_values(x,p,w,fn)
        loc.extend([{**z,'scheme':label} for z in a]);lib.extend([{**z,'scheme':label} for z in b])
        c,e,v=rna_values(x,raw,meta,w,fn)
        rna.extend([{**z,'scheme':label} for z in c]);rna_fit.extend([{**z,'scheme':label} for z in e])
        sample[label]=v
        wted.append(pd.DataFrame(dict(landmark=x.landmark,name=x.name,id10=x.id10,scheme=label,high=w[:,0],low=w[:,1])))
    direct=[]
    for label,w in analyses.items():
        if label in ['projection','same_genes','early_RNA']:continue
        e=analyses['early_RNA']
        y=x.log2_adult_genotype.to_numpy()
        def proj(mat):
            a=fn(mat*y[:,None])/fn(mat)
            return a[:,0]-a[:,1]
        boot=proj(w)-proj(e)
        point=((w[:,0]-w[:,1])-(e[:,0]-e[:,1]))@y
        libdiff=next(a for a in linear(sample[label]-sample['early_RNA'],meta) if a['age']=='adult')
        direct.append(dict(scheme=label,reference='early_RNA',estimate=point,chr_low=np.quantile(boot,.025),chr_high=np.quantile(boot,.975),
                           library=libdiff['estimate'],low=libdiff['low'],high=libdiff['high']))
    out=pd.DataFrame(loc)
    old=read(TAB/'gene_locations.tsv.gz')
    old=old[(old.stage=='adult')&old.area.str.endswith('_common')&old.measure.eq('ratio')].copy()
    old['key']=old.area.str.replace('_common','',regex=False)
    check=out[out.scheme=='projection'].merge(old,left_on=['area','assay'],right_on=['key','mark'],validate='1:1')
    assert len(check)==18
    np.testing.assert_allclose(check.estimate_x,check.estimate_y,atol=1e-6)
    write(out,TAB/'gene_cross_location.tsv')
    write(pd.DataFrame(lib),TAB/'gene_cross_library.tsv.gz')
    write(pd.DataFrame(rna),TAB/'gene_cross_rna.tsv')
    write(pd.DataFrame(rna_fit),TAB/'gene_cross_rna_model.tsv')
    write(pd.concat(wted,ignore_index=True),TAB/'gene_cross_weights.tsv.gz')
    write(pd.DataFrame(direct),TAB/'gene_cross_adjustment.tsv')
    print(out.query("scheme=='projection' and assay in ['me3','ac','ub']")[[
         'area','assay','estimate','chr_low','chr_high','local_minus_estimate','local_minus_chr_low','local_minus_chr_high']].round(3))
    print(pd.DataFrame(rna).query("scheme in ['projection','same_genes','body'] and measure in ['early','adult','adult_minus_early']").round(3).to_string(index=False))
    print(pd.DataFrame(direct).round(3).to_string(index=False))

if __name__=='__main__':run()
