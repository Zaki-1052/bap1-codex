# investigations/valleys/external.py
"""Direct cortical null and isoform effects at the cerebellar methylation and chromatin classes."""
from fate import load,ann,transition,COHORTS,cohorts
from li_matrix import *
from scipy.stats import t as student

STATE=['all','early_only','other_than_early_only','no_remnant','retained_part','both','outside']
PRIMARY=['R_gain','R_below','Ub_R_gain','Ub_R_below','inactive_both','inactive_ub','active_both','active_ub']
COMPARE=[('R_gain','R_below'),('Ub_R_gain','Ub_R_below'),('inactive_both','inactive_ub'),('active_both','active_ub'),
         ('active_both','inactive_both'),('active_ub','inactive_ub')]


def effect_columns(samples,v,early,late):
    """Build explicitly oriented contrasts. Use only disjoint halves for the lab DNA estimates."""
    i=np.array([2-early,4-early])
    j=np.array([10-late,12-late])
    assert set(i)<={0,1,2,3} and set(j)<={8,9,10,11}
    lab12=v[:,i].mean(1)
    labad=v[:,j].mean(1)
    change=v[:,j+4].mean(1)-labad
    data=dict(lab12=lab12,lab_adult=labad,lab_normal=labad-lab12,lab_effect=change,
              lab_interaction=change-(v[:,i+4].mean(1)-lab12))
    external=pd.DataFrame(v[:,16:],columns=samples[16:])
    # Retain the mean of two WT and two KO libraries, and the four possible cross-library differences.
    controls=[f'GSM{i}' for i in LATE[:2]]
    wt=external[controls].mean(1).values
    data['Li_WT']=wt
    ko=external[[f'GSM{i}' for i in LATE[2:]]].mean(1).values
    data['Li_cKO']=ko
    data['Li_delta']=ko-wt
    for l,r in product(range(2),repeat=2):
        data[f'Li_pair{l}{r}']=external[f'GSM{LATE[l+2]}']-external[f'GSM{LATE[r]}']
    if f'GSM{DAY0[0]}' in samples:
        young=external[[f'GSM{i}' for i in DAY0[:6]]].mean(1).values
        mut=external[[f'GSM{i}' for i in DAY0[6:]]].mean(1).values
        data.update(Li_P0_WT=young,Li_P0_KO=mut,Li_P0=mut-young,Li_normal=wt-young,
                   Li_mut_age=ko-mut,Li_interaction=(ko-wt)-(mut-young))
    if GU[0] in samples:
        gu=external[GU].values.reshape(len(v),4,2)
        g=gu.mean(2)
        data['Gu_WT']=g[:,0]
        for j,tag in enumerate(['a1','a2','dN'],1):
            data['Gu_'+tag]=g[:,j]-g[:,0]
            for l,r in product(range(2),repeat=2):
                data[f'Gu_{tag}_{l}{r}']=gu[:,j,l]-gu[:,0,r]
        data['Gu_dN_minus_a2']=g[:,3]-g[:,2]
        data['Gu_a1_minus_a2']=g[:,1]-g[:,2]
        data['Gu_a1_minus_dN']=g[:,1]-g[:,3]
    return pd.DataFrame(data)


def external_chrom(x):
    q=read(OTHER/'external_signal.tsv.gz')
    d=read(TAB/'li_labels.tsv.gz')
    for ref in [q,d]:
        for field in ['chrom','panel','row','center']:
            np.testing.assert_array_equal(x[field],ref[field])
    data={k:d[k].astype(float) for k in d.columns[4:]}
    for tag in ['core','near','broad']:
        for name in ['P39_me3_WT1','P39_me3_WT2','P39_me3_KO1','P39_me3_KO2',
                     'P18_FLAG','P18_IN','P21_DNMT3A','P21_DNMT3A_dN','P21_Neu_me3','P21_Neu_U','P21_Neu_k4','P21_Neu_IN']:
            data[name+'_'+tag]=q[name+'_'+tag].values
        z=lambda name:np.log2(q[name+'_'+tag].values+.25)
        data['Li_H3K27me3_'+tag]=(z('P39_me3_KO1')+z('P39_me3_KO2')-z('P39_me3_WT1')-z('P39_me3_WT2'))/2
        data['Gu_flag_input_'+tag]=z('P18_FLAG')-z('P18_IN')
        data['Gu_dN_occupancy_'+tag]=z('P21_DNMT3A_dN')-z('P21_DNMT3A')
        for k in ('me3','U','k4'):
            data['Gu_'+k+'_input_'+tag]=z('P21_Neu_'+k)-z('P21_Neu_IN')
    return pd.DataFrame(data)


def groups(x,m):
    subsets=dict(cohorts(x))
    regions=pd.read_parquet(KEEP/'regions.parquet',use_threads=False)
    for e,l in product([1,2],repeat=2):
        masks,_,_=transition(x,regions,m,30,e,l)
        data={}
        for key,indices in subsets.items():
            panel,group=key
            if group not in PRIMARY:continue
            for tag in STATE:
                data[(panel,group,tag)]=indices[masks[tag][indices]]
        yield e,l,data


def estimates(frame,ok,x,groups,info,jackstore,features):
    c=pd.Categorical(x.chrom,categories=AUTO).codes
    v=frame.to_numpy(float)
    assert np.isfinite(v[ok]).all()
    results={}
    counts={}
    for (panel,group,state),ix in groups.items():
        use=ix[ok[ix]]
        if len(use)<10:continue
        key=(panel,group,state)
        val=v[use]
        sums=np.zeros((19,val.shape[1]))
        np.add.at(sums,c[use],val)
        ct=np.bincount(c[use],minlength=19)
        if np.count_nonzero(ct)<3:continue
        results[key]=np.vstack([val.mean(0),(val.sum(0)-sums)/(len(val)-ct[:,None])])
        counts[key]=(len(ix),len(use))
    for (panel,g,s),arr in results.items():
        diffs=[('group','',arr,0)]
        for a,b in COMPARE:
            if a==g and (panel,b,s) in results:
                diffs.append(('comparison',b,arr-results[panel,b,s],counts[panel,b,s][1]))
        if s=='early_only' and (panel,g,'other_than_early_only') in results:
            d=panel,g,'other_than_early_only'
            diffs.append(('within','other_than_early_only',arr-results[d],counts[d][1]))
        n_all,n_kept=counts[panel,g,s]
        for test,ref,y,n_ref in diffs:
            key=(*info,panel,g,s,test,ref)
            jackstore.setdefault(key,[]).append((y,n_all,n_kept,n_ref))
            features[info]=list(frame)


def save(rows,features,mode):
    out=[]
    for key,parts in rows.items():
        if len(parts)<4:continue
        assert len(parts)==4
        measurements=features[key[:2]]
        a=np.stack([z[0] for z in parts])
        samples=np.array([z[1:] for z in parts])
        obs=a[:,0,:]
        average=a.mean(0)
        jk=average[1:]
        score=average[0]
        e=student.ppf(.975,18)*np.sqrt(18/19*np.sum((jk-jk.mean(0))**2,axis=0))
        header=dict(zip(['support','window','panel','group','state','category','reference'],key))
        header.update(n_initial=samples[:,0].mean(),n_min=samples[:,1].min(),n_max=samples[:,1].max(),
                      n_ref_min=samples[:,2].min(),n_ref_max=samples[:,2].max())
        for j,k in enumerate(measurements):
            out.append(dict(**header,measure=k,value=score[j],lo=score[j]-e[j],hi=score[j]+e[j],
                            min_split=obs[:,j].min(),max_split=obs[:,j].max()))
    result=pd.DataFrame(out)
    write(result,TAB/f'external_{mode}.tsv.gz',float_format='%.9g')
    return result


def run(mode):
    x,m=load()
    folds=list(groups(x,m))
    modes=['P39','P39Gu'] if mode=='P39' else ['both','bothGu']
    for name in modes:
        rows={};features={}
        samples,n,v=dataset(name,x)
        for early,late,indices in folds:
            for j,k in enumerate(['core','near','flank']):
                frame=effect_columns(samples,v[:,j],early,late)
                estimates(frame,n[:,j]>0,x,indices,(name,k),rows,features)
        out=save(rows,features,name)
        fields=['lab_effect','lab_normal','Li_WT','Li_delta','Li_normal','Li_P0','Gu_WT','Gu_a1','Gu_a2','Gu_dN']
        z=out[(out.panel=='ring')&out.measure.isin(fields)&(out.category=='group')&(out.window=='core')&
              (out.group.isin(['R_gain','R_below']))]
        print(name,z.pivot(index=['group','state','n_min','n_max'],columns='measure',values='value').round(2).to_string(),flush=True)
    if mode=='P39':
        rows={};features={}
        info=external_chrom(x)
        write(pd.concat([x[['panel','row','chrom','center']],info],axis=1),TAB/'chromatin_at_anchors.tsv.gz',float_format='%.9g')
        ok=np.isfinite(info.to_numpy()).all(1)
        print('all chromatin profiles complete',ok.sum(),flush=True)
        for _,_,indices in folds:
            estimates(info,ok,x,indices,('tracks','native'),rows,features)
        z=save(rows,features,'chromatin')
        terms=['P39_cKO_hypo_401','P0_to_P39_up_401','P0_to_P39_down_401','P39_me3_gain','Li_H3K27me3_near',
               'Gu_U_input_near','Gu_dN_occupancy_near','Gu_flag_input_near']
        a=z[(z.panel=='ring')&z.measure.isin(terms)&(z.category=='group')&z.group.isin(['R_gain','R_below'])]
        print(a.pivot(index=['group','state'],columns='measure',values='value').round(3).to_string())


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('mode',choices=['P39','all'])
    run(p.parse_args().mode)
