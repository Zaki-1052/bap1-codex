# investigations/valleys/conditional.py
"""Does evidence of a local acquisition deficit persist after matching the normal gain?"""
from fate import *
from li_matrix import dataset
sys.path.insert(0,str(R/'investigations/ring_dna'))
from balance import overlap

STEPS=['observed','DNA','DNA_location','DNA_state','DNA_Ub','all_changes','cortical','cortical_DNA']
FIELDS=['core_total_normal','core_total_mut_age','core_total_P12_ctrl','core_total_adult_ctrl',
        'core_total_P12','core_total_adult','core_total_interaction','core_mc_adult','core_hmc_adult','flank_total_adult',
        'spatial_total_adult','near_adult_ac_d','near_adult_ub_d','near_adult_atac_d','near_adult_me3_d',
        'near_adult_ring_d','q30_near_earlier_batch_d','Gu_dN','Gu_a1','Gu_a2','Li_delta','P39_cKO_hypo_401']


def public_profiles(x):
    d=read(TAB/'li_labels.tsv.gz')
    np.testing.assert_array_equal(d.center,x.center)
    # A separate small analysis uses only positions measured across all three studies.
    for label in ['P39Gu']:
        labs,n,v=dataset(label,x)
        a=v[:,0]
        assert len(labs)==28
        d['Li_wt']=a[:,16:18].mean(1)
        d['Li_delta']=a[:,18:20].mean(1)-a[:,16:18].mean(1)
        d['Gu_wt']=a[:,20:22].mean(1)
        for j,name in enumerate(['a1','a2','dN']):
            d['Gu_'+name]=a[:,22+2*j:24+2*j].mean(1)-a[:,20:22].mean(1)
        d['joint_N']=n[:,0]
    return d


def covars(w,early,late):
    dna={}
    for zone,mark in product(['core','flank'],['total','hmc']):
        for g,f in [('adult',late),('P12',early)]:
            val=w[f'{zone}_{g}_{mark}_B{f}_c'].to_numpy()
            name=f'{g}_{mark}_{zone}'
            dna[name]=val
            if zone=='core' and mark=='total':
                dna[name+'_sq']=(val-val.mean())**2
                dna[name+'_sqrt']=np.sqrt(np.clip(val,0,100))
    entries=dict(cpg=np.log1p(w.cpg),gc=w.gc,tss=np.log1p(w.tss_dist),island=np.log1p(w.distance_island),
                visible=w.visible_500,earlier_c=w.q30_near_earlier_batch_c)
    original=['near_P12_ac_c','near_P12_me3_c','near_P12_ub_c','near_adult_ac_c','near_adult_me3_c',
              'near_adult_atac_c','near_adult_k36me2_c','P20','P10']
    ub=['near_adult_ub_c','near_adult_ub_d']
    post=['near_adult_ac_d','near_adult_me3_d','near_adult_atac_d','near_adult_k36me2_d']
    ext=['Li_wt','Li_delta','Gu_wt','Gu_a1','Gu_dN']
    baseline=[*dna,*entries]
    fields={'observed':[],'DNA':list(dna),'DNA_location':baseline,'DNA_state':baseline+original,
            'DNA_Ub':baseline+original+ub,'all_changes':baseline+original+ub+post,
            'cortical':ext,'cortical_DNA':ext+list(dna)}
    raw=pd.DataFrame({**dna,**entries,**{key:w[key] for key in original+ub+post+ext}})
    return raw,fields


def one_set(w,v,positive,early,late,models,head):
    base=w.reset_index(drop=True)
    assayed=v.reset_index(drop=True)
    raw,spec=covars(base,early,late)
    records=[];hold=[];summary=[];checks=[];saved=[]
    for model_name in models:
        use=raw[spec[model_name]].notna().all(1).to_numpy()
        if model_name.startswith('cortical_'):assert use.sum()==(w.joint_N>0).sum()
        d=raw.loc[use,spec[model_name]].to_numpy(float)
        y=positive[use]
        features=assayed[FIELDS].loc[use]
        # Outcome-specific missingness: retain all loci for the lab-only contrasts.
        # Mask unavailable external contrasts and label the resulting analysis population.
        if not model_name.startswith('cortical'):
            features=features.drop(columns=['Li_delta','Gu_dN','Gu_a1','Gu_a2'])
        values=features.to_numpy(float)
        assert np.isfinite(values).all()
        a,b,dg=overlap(d,y)
        h=dict(**head,model=model_name,early=early,late=late,n1=y.sum(),n0=(~y).sum())
        summary.append(dict(**h,ess1=1/(a@a),ess0=1/(b@b),max1=a.max(),max0=b.max(),**dg))
        if head['cut']==30:
            saved.append(pd.DataFrame(dict(**h,x_index=w.index[use],gain_weight=a,below_weight=b)))
        for key in spec[model_name]:
            c=raw.loc[use,key].to_numpy(float)
            checks.append(dict(**h,col=key,mean1=a@c,mean0=b@c))
        for j,key in enumerate(features):
            val=values[:,j]
            records.append(dict(**h,measure=key,high=a@val,low=b@val,difference=(a-b)@val))
        # Hold the control-derived segment definitions fixed and refit weights after each omission.
        if head['cut']==30 and head['subset']=='early_only':
            chrom=w.chrom.to_numpy()[use]
            for c in AUTO:
                idx=chrom!=c
                aa,bb,ver=overlap(d[idx],y[idx])
                hold.append(dict(**h,chrom=c,ess1=1/(aa@aa),ess0=1/(bb@bb),status=ver['status'],
                    **dict(zip(features.columns,(aa-bb)@values[idx]))))
    return records,summary,checks,saved,hold


def summarize(out,diag,omitted):
    keys=['panel','subset','cut','model']
    results=[]
    for group,q in out.groupby(keys):
        z=diag
        o=omitted
        for k,s in zip(keys,group):
            z=z[z[k].eq(s)]
            o=o[o[k].eq(s)]
        assert len(z)==4
        for key,a in q.groupby('measure'):
            assert len(a)==4
            mean=a.difference.mean()
            if len(o):
                assert len(o)==76
                jk=o.groupby('chrom')[key].mean().to_numpy()
                r=student.ppf(.975,18)*np.sqrt(18/19*((jk-jk.mean())**2).sum())
                flagged=int((~o.status.isin(['unweighted','balanced'])).sum())
            else:r=np.nan;flagged=0
            results.append(dict(**dict(zip(keys,group)),measure=key,n1_min=a.n1.min(),n1_max=a.n1.max(),
                  n0_min=a.n0.min(),n0_max=a.n0.max(),high=a.high.mean(),low=a.low.mean(),delta=mean,lo=mean-r,hi=mean+r,
                  smallest=a.difference.min(),largest=a.difference.max(),ess1=z.ess1.min(),ess0=z.ess0.min(),
                  max_error=z.error.max(),weak=int((~z.status.isin(['unweighted','balanced'])).sum()),flagged_omit=flagged))
    return pd.DataFrame(results)


def main():
    x,m=load()
    x=ann(x)
    ext=public_profiles(x)
    extras=['Li_wt','Li_delta','Gu_wt','Gu_a1','Gu_dN','Gu_a2','P39_cKO_hypo_401','joint_N']
    x=pd.concat([x,ext[extras]],axis=1)
    assert x.columns.is_unique
    eligible=x.ring_direction.isin(['gain','other'])&x.panel.eq('ring')
    regions=pd.read_parquet(KEEP/'regions.parquet',use_threads=False)
    estimates=[];quality=[];balance=[];wgt=[];omissions=[]
    for e,l in product([1,2],repeat=2):
        vec=values(x,e,l)
        vec=pd.concat([vec,ext[extras]],axis=1)
        for cut in CUTS:
            status,_,_=transition(x,regions,m,cut,e,l)
            for tag in ['early_only','outside','both','other_than_early_only']:
                ok=eligible&status[tag]
                y=x.ring_direction[ok].eq('gain').to_numpy()
                spec=STEPS if tag=='early_only' else ['observed','DNA','DNA_Ub','all_changes']
                result=one_set(x[ok],vec[ok],y,e,l,spec,dict(panel='ring',cut=cut,subset=tag))
                for z,q in zip([estimates,quality,balance,wgt,omissions],result):z.extend(q)
            print(e,l,cut,len(estimates),flush=True)
    for label,rows in [('observations',estimates),('support',quality),('balance',balance),('omissions',omissions)]:
        write(pd.DataFrame(rows),TAB/f'conditional_{label}.tsv.gz',float_format='%.10g')
    pd.concat(wgt,ignore_index=True).to_parquet(TAB/'conditional_weights.parquet',index=False,compression='zstd')
    table=summarize(pd.DataFrame(estimates),pd.DataFrame(quality),pd.DataFrame(omissions))
    write(table,TAB/'conditional.tsv.gz',float_format='%.10g')
    print(table.query("subset=='early_only' and cut==30 and measure in ['core_total_adult','core_total_normal','core_total_mut_age']").round(3).to_string(index=False))


if __name__=='__main__':main()
