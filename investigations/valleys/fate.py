# investigations/valleys/fate.py
"""Separate edge retreat from disappearance of the entire early low-modification segment."""
from strata import *
import bioframe
from scipy.stats import norm

STATES=['early_only','retained_part','no_remnant','both','adult_only','outside','other_than_early_only','all']
COHORTS=['R_gain','R_below','Ub_R_gain','Ub_R_below','outside_Ub_gain','H2A_below','inactive_both',
         'inactive_ub','active_both','active_ub']
COVS=['ctrl_ac','young_ac','ctrl_me3','young_me3','log_n','visible_200','visible_500',
      'near_adult_ac_c','near_adult_ac_d','near_adult_ub_d','near_adult_atac_c','near_adult_atac_d',
      'near_adult_me3_c','near_adult_me3_d','near_adult_k36me2_d','near_adult_z_d','near_adult_gst_d',
      'near_P12_ac_c','near_P12_ac_d','near_P12_me3_c','near_P12_me3_d','near_P12_ub_d',
      'near_adult_ring_d','q30_near_earlier_batch_d','unique_near_earlier_batch_d',
      'P20','P14','P10','P21','P7','Zhao','Laas','access_gain','ac_gain','ub_gain','me3_gain','ring_near','outside_cgi']


def ann(x):
    h=read(OTHER/'normal_features.tsv.gz')
    assert np.array_equal(h.center,x.center)
    for k in ['P20','P14','P10','P21','P7','Zhao','Laas']:x[k]=h[k]
    x['log_n']=np.log2(x.N_core)
    x['access_gain']=x.atac_direction.eq('gain')
    for k in ['ac','ub','me3']:x[k+'_gain']=x[k+'_direction'].eq('gain')
    x['ring_near']=x.gains_10000.gt(0)
    x['outside_cgi']=x.distance_island.gt(2000)
    assert np.isfinite(x[COVS].to_numpy(float)).all()
    return x


def cohorts(x):
    yes=x.ring_direction.eq('gain')
    no=x.ring_direction.eq('other')
    h=x.ub_direction.eq('gain')
    ac=x.ctrl_ac
    for panel in ['ub','ring']:
        p=x.panel.eq(panel)
        masks=[yes,no,h&yes,h&no,~h&yes,x.ub_direction.eq('other')&yes,h&yes&~ac,h&no&~ac,h&yes&ac,h&no&ac]
        for label,v in zip(COHORTS,masks):
            yield (panel,label),np.flatnonzero(p&v)


def transition(x,regions,assignment,cut,early,late):
    frames=[]
    for k in [f'P12_{early}',f'adult_{late}']:
        a=assignment[(assignment.source==k)&(assignment.cut==cut)].sort_values('i')
        assert np.array_equal(a.i,x.index)
        frames.append(a.low_region.to_numpy())
    u,v=frames
    t=regions[(regions.cut==cut)&regions.eligible]
    a=t[t.source.eq(f'P12_{early}')].copy()
    b=t[t.source.eq(f'adult_{late}')]
    assert np.isin(u[u>=0],a.id).all() and np.isin(v[v>=0],b.id).all()
    p=bioframe.count_overlaps(a[COLUMNS],b[COLUMNS])
    assert np.array_equal(p.start,a.start)
    same=p['count'].gt(0).to_numpy()
    retained=np.isin(u,a.id.to_numpy()[same])
    early_only=(u>=0)&(v<0)
    assert (retained[(u>=0)&(v>=0)]).all()
    status=[early_only,early_only&retained,early_only&~retained,(u>=0)&(v>=0),(u<0)&(v>=0),(u<0)&(v<0),
           ~early_only,np.ones(len(x),bool)]
    assert np.all(sum(t.astype(int) for t in status[1:6])==1)
    return dict(zip(STATES,status)),u,v


def values(x,early,late):
    v,columns=split_values(x,early,late)
    data=pd.DataFrame(v,columns=columns)
    data['spatial_total_adult']=data.core_total_adult-data.flank_total_adult
    data['spatial_total_normal']=data.core_total_normal-data.flank_total_normal
    data['spatial_total_interaction']=data.core_total_interaction-data.flank_total_interaction
    for t in ['core_total_adult','core_total_normal','core_total_mut_age']:
        data[t+'_above5']=data[t].gt(5)
        data[t+'_below5']=data[t].lt(-5)
    return pd.concat([data,x[COVS]],axis=1)


def jack(x,scores,names,indices,sign):
    idx=np.concatenate(indices)
    group=np.repeat(np.arange(len(indices)),[len(i) for i in indices])
    assert len(idx)==len(set(idx))
    c=pd.Categorical(x.chrom.to_numpy()[idx],categories=AUTO).codes
    nv=scores.shape[1]
    array=np.zeros((19,len(indices),nv+1))
    np.add.at(array,(c,group),np.column_stack([np.ones(len(idx)),scores[idx]]))
    left=np.concatenate([array.sum(0,keepdims=True),array.sum(0)[None]-array])
    dn=left[:,:,[0]]
    y=np.divide(left[:,:,1:],dn,out=np.full_like(left[:,:,1:],np.nan),where=dn>0)
    return np.einsum('p,cpk->ck',sign,y)


def summarize():
    x,m=load()
    x=ann(x)
    regs=pd.read_parquet(KEEP/'regions.parquet',use_threads=False)
    groups=dict(cohorts(x))
    metrics=[];sites=[];jacks={}
    for cut,early,late in product(CUTS,[1,2],[1,2]):
        masks,ed,ad=transition(x,regs,m,cut,early,late)
        data=values(x,early,late)
        names=list(data.columns);matrix=data.to_numpy(float)
        info=dict(cut=cut,early=early,late=late)
        flags=np.select([masks[k] for k in STATES[1:6]],STATES[1:6],default='unknown')
        assert 'unknown' not in flags
        sites.append(x[['panel','row','chrom','center']].assign(**info,state=flags,young_region=ed,old_region=ad))
        for (panel,key),idx in groups.items():
            for stratum,mask in masks.items():
                chosen=idx[mask[idx]]
                n=len(chosen)
                aug=dict(**info,panel=panel,group=key,state=stratum,n=n,n_total=len(idx),fraction=n/len(idx))
                if not n:
                    metrics.append(aug)
                    continue
                ids=ed[chosen]
                feat=dict(n_chr=x.chrom.iloc[chosen].nunique(),n_early=len(np.unique(ids[ids>=0])),
                          n_25kb=len(set(zip(x.chrom.iloc[chosen],x.center.iloc[chosen]//25000))))
                z=matrix[chosen].mean(0)
                p=dict(zip(names,z))
                metrics.append(dict(**aug,**feat,**p,contribution=p['core_total_adult']*n/len(idx)))
                record=jack(x,matrix,names,[chosen],[1.])
                np.testing.assert_allclose(record[0],z,atol=1.e-7)
                jacks.setdefault((cut,panel,key,stratum),[]).append(record)
        print(info,len(metrics),flush=True)
    w=pd.DataFrame(metrics)
    write(w,TAB/'fate_splits.tsv.gz',float_format='%.10g')
    pd.concat(sites,ignore_index=True).to_parquet(TAB/'fate_assignments.parquet',compression='zstd',index=False)
    return jacks,w,names


def integrate(jacks,w,names):
    pairs=[('R_gain','R_below'),('Ub_R_gain','Ub_R_below'),('inactive_both','inactive_ub'),
           ('active_both','active_ub'),('active_both','inactive_both'),('Ub_R_gain','outside_Ub_gain')]
    allrows=[]
    for key,rep in jacks.items():
        cut,panel,group,category=key
        if len(rep)!=4:continue
        rows=w[(w.cut==cut)&(w.panel==panel)&(w.group==group)&(w.state==category)]
        assert len(rows)==4
        z=np.stack(rep)
        target=[('absolute','',z)]
        for a,b in pairs:
            if group==a and len(jacks.get((cut,panel,b,category),[]))==4:
                target.append(('group',b,z-np.stack(jacks[cut,panel,b,category])))
        if category=='early_only':
            target.append(('position','other_than_early_only',z-np.stack(jacks[cut,panel,group,'other_than_early_only'])))
        for kind,ref,full in target:
            mean=full.mean(0)
            jk=mean[1:]
            h=student.ppf(.975,18)*np.sqrt(18/19*np.sum((jk-jk.mean(0))**2,axis=0))
            header=dict(cut=cut,panel=panel,group=group,state=category,category=kind,reference=ref,
                        n_min=rows.n.min(),n_max=rows.n.max(),denom=rows.n_total.iloc[0],n25_min=rows.n_25kb.min(),
                        n25_max=rows.n_25kb.max(),fraction=rows.fraction.mean(),contribution=rows.contribution.mean() if kind=='absolute' else np.nan)
            for j,field in enumerate(names):
                allrows.append(dict(**header,measure=field,value=mean[0,j],lo=mean[0,j]-h[j],hi=mean[0,j]+h[j],
                                  min_split=full[:,0,j].min(),max_split=full[:,0,j].max()))
    d=pd.DataFrame(allrows)
    write(d,TAB/'fate.tsv.gz',float_format='%.9g')
    show=d.query("panel=='ring' and group in ['R_gain','R_below'] and cut==30 and category=='absolute' and "
                 "measure in ['core_total_adult','core_total_mut_age','core_total_normal','near_adult_ac_d',"
                 "'Zhao','near_adult_atac_d','near_adult_ub_d','near_adult_me3_d','near_P12_ac_d','early_ctrl']")
    print(show.pivot(index=['group','state','n_min','n_max'],columns='measure',values='value').round(2).to_string())


if __name__=='__main__':integrate(*summarize())
