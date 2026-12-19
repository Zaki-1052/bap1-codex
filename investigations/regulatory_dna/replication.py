# investigations/regulatory_dna/replication.py
"""Compare independent collections on all eligible windows with explicit denominators."""
from split_markers import *

LABELS=['p12_WT','adult_WT','p12_effect','adult_effect','interaction','M','H','lower5','higher5',
        'holds_both','holds_ac','held_K','held_R','held_A','held_ATAC','ub_gain']
PROGRAMS=['small','large','pooled']
REQUIRED={'small':[1,1,1,3],'large':[2,3,4,3],'pooled':[3,3,5,6]}
COMPARISON=np.array([1.,-1.])
CROSS=np.array([1.,-1.,-1.,1.])


def frame():
    records=read(TAB/'collection_sources.tsv').set_index('chrom')
    tiles=[]
    for c in AUTO:
        path=SPLIT/(c+'.parquet')
        assert hash_file(path)==records.at[c,'sha256']
        table=pd.read_parquet(path,use_threads=False)
        cols=['chrom','start','n','clean','wide','ub_gain','ub_loss','visible','gc']
        data=ac.load(c,cols+[f'{k}{i}' for k in ['total','mc','hmc'] for i in range(16)],True)
        a=data[data.clean&data.wide&(data.n>=5)].reset_index(drop=True)
        np.testing.assert_array_equal(table.start,a.start)
        assert table.chrom.eq(c).all()
        tiles.append(pd.concat([a,table.drop(columns=['chrom','start'])],axis=1))
    x=pd.concat(tiles,ignore_index=True)
    assert len(x)==1478795 and not x.duplicated(['chrom','start']).any()
    x['chr']=x.chrom.str[3:].astype('i4')
    x['local_region']=x.chr*1000+x.start//1000000
    return x


def raw_markers(x,collection,rule):
    stem=['k4','ring','ac','atac']
    offset='_d' if collection=='pooled' else '_'+collection
    suffix='_pool' if collection=='pooled' else '_'+collection+'_pool'
    fc=x[[k+offset for k in stem]].to_numpy(float)
    n=x[[k+suffix for k in stem]].to_numpy(float)
    threshold={'depth':3*np.array(REQUIRED[collection]),'main':10,'none':0}[rule]
    signal=(fc*np.array([1,1,-1,1])>.5)&(n>=threshold)
    return fc,signal


def outcomes(x,e,a):
    design,held=traj.age_indices(e,a)
    def obs(label):
        v=x[[f'{label}{i}' for i in range(16)]].to_numpy(float)
        return v[:,design].reshape(-1,2,2).mean(2),v[:,held.ravel()].reshape(-1,4,2).mean(2)
    t,y=obs('total')
    h,u=obs('hmc')
    _,m=obs('mc')
    early=y[:,1]-y[:,0]
    late=y[:,3]-y[:,2]
    y0=np.column_stack([y[:,0],y[:,2],early,late,late-early,m[:,3]-m[:,2],u[:,3]-u[:,2],late< -5.-1.e-6,late>5.+1.e-6])
    shift=t[:,1]-t[:,0]
    # Label age from independent controls, irrespective of test outcomes.
    groups={'all':np.ones(len(x),bool),'gain':shift>=20,'loss':shift<=-20,'stable':abs(shift)<=5}
    groups['middle']=~(groups['gain']|groups['loss']|groups['stable'])
    coarse=np.floor(t/10).astype(int)
    b=np.floor(h/5).astype(int)
    code=((coarse[:,0]*12+coarse[:,1])*22+b[:,0])*22+b[:,1]
    assert np.all(t>=0) and t.max()<=100.001 and b.max()<=20
    return groups,y0,code.astype('i4')


def calculate(chrom,keys,group,measure,delta):
    # Input group is an integer code 0 to either 1 or 3. Min-count weights
    # standardize all arms to exactly the same discrete distribution.
    levels=len(delta)
    assert np.isfinite(measure).all()
    m,ix=np.unique(keys,return_inverse=True)
    which=ix*levels+group
    cells=np.bincount(which,minlength=levels*len(m)).reshape(-1,levels)
    shared=cells.min(1)
    if shared.sum()<25:return None
    w=shared[ix]/cells[ix,group]
    sums=[];n=[]
    for k in range(levels):
        j=(group==k)&(w>0)
        cw=w[j];c=chrom[j]
        if len(np.unique(c))<2:return None
        selected=measure[j]
        yi=np.column_stack([np.ones(len(c)),selected])*cw[:,None]
        v=np.column_stack([np.bincount(c,weights=b,minlength=20) for b in yi.T])
        a=v.sum(0)-v
        assert (a[:,0]>0).all() and abs(a[0,0]-shared.sum())<1.e-4
        sums.append(a[:,1:]/a[:,:1])
        n.append(dict(eligible=int((group==k).sum()),included=len(c),mass=shared.sum(),
                      effective=cw.sum()**2/(cw@cw),shared_bins=int((shared>0).sum()),
                      down5=int(selected[:,7].sum()),up5=int(selected[:,8].sum()),
                      held_both=int(selected[:,9].sum()),held_ac=int(selected[:,10].sum())))
    y=np.stack(sums)
    contrast=np.einsum('j,jkm->km',delta,y)
    return [*sums,contrast],n


def register(result,meta,labels,values,support):
    if values is None:return
    estimates,counts=values
    for tag,num in zip(labels[:-1],counts,strict=True):support.append(dict(**meta,arm=tag,**num))
    for tag,z in zip(labels,estimates,strict=True):
        key=tuple((k,v) for k,v in meta.items() if k!='split')+(('arm',tag),)
        result[key][meta['split']]=z


def run():
    q=frame()
    ch=q.chr.values
    bins=q.local_region.values
    ub=(q.ub_gain&~q.ub_loss).values
    regs=defaultdict(dict);support=[];members=[];failed=[]
    reference=pd.read_parquet(ac.TAB/'windows.parquet',columns=['chrom','start','flag_both','flag_ac_loss',
              'gain11','gain12','gain21','gain22'],use_threads=False)
    idx=pd.MultiIndex.from_frame(q[['chrom','start']]).get_indexer(pd.MultiIndex.from_frame(reference[['chrom','start']]))
    assert (idx>=0).all()
    for (e,a) in traj.FOLDS:
        age,y,conditions=outcomes(q,e,a)
        split=str(e)+str(a)
        assert np.array_equal(np.flatnonzero(age['gain']),idx[reference['gain'+split].values])
        for group in PROGRAMS:
            for rule in (['main'] if group=='pooled' else ['depth','main','none']):
                meta0=dict(split=split,source=group,depth=rule)
                _,defined=raw_markers(q,group,rule)
                held={'small':'large','large':'small','pooled':'pooled'}[group]
                other,checks=raw_markers(q,held,'depth' if group!='pooled' else 'main')
                k,r,ac0,atac=defined.T
                if group=='pooled':
                    np.testing.assert_array_equal((k&r)[idx],reference.flag_both)
                    np.testing.assert_array_equal(ac0[idx],reference.flag_ac_loss)
                kr=k&r&~ac0
                ac_low=ac0&~(k&r)
                both=k&r&ac0
                hc=checks[:,0]&checks[:,1]
                ha=checks[:,2]
                for label,j in age.items():
                    if label!='gain' and rule not in ['depth'] and group!='pooled':continue
                    meta=dict(**meta0,age=label)
                    members.append(dict(**meta,all_regions=j.sum(),KR=(j&kr).sum(),ac_low=(j&ac_low).sum(),
                          overlap=(j&both).sum(),remaining=(j&~(kr|ac_low|both)).sum()))
                    comparisons=[('difference',j&(kr|ac_low))]
                    if label=='gain' and (rule=='depth' or group=='pooled'):
                        comparisons.append(('ub_gain',j&ub&(kr|ac_low)))
                    for family,mask in comparisons:
                        ii=np.where(mask)[0]
                        z=np.column_stack([y[ii],hc[ii],ha[ii],other[ii],ub[ii]])
                        arm=ac_low[ii].astype(int)
                        controls={'raw':np.zeros(len(ii),int),'four_states':conditions[ii]}
                        if label in ['all','gain'] and family=='difference':controls['same_Mb']=bins[ii]
                        for adjust,key in controls.items():
                            info=dict(**meta,design=family,weight=adjust)
                            v=calculate(ch[ii],key,arm,z,COMPARISON)
                            if v is None:failed.append(info);continue
                            register(regs,info,['KR','Ac','KR_minus_Ac'],v,support)
                    if label=='gain' and (group=='pooled' or rule=='depth'):
                        # [K+R+, K+R-, K-R+, K-R-]. Leave Ac free.
                        ii=np.where(j)[0]
                        arm=(~k[ii]).astype(int)*2+(~r[ii]).astype(int)
                        z=np.column_stack([y[ii],hc[ii],ha[ii],other[ii],ub[ii]])
                        info=dict(**meta,design='factorial',weight='four_states')
                        v=calculate(ch[ii],conditions[ii],arm,z,CROSS)
                        if v is None:failed.append(info)
                        else:register(regs,info,['both','K_only','R_only','none','interaction'],v,support)
                print(split,group,rule,len(regs),flush=True)
    summary=[];detail=[]
    for key,by in regs.items():
        if len(by)!=4:continue
        a=np.stack(list(by.values()))
        z=a.mean(0)
        low,high=traj.margins(z)
        for j,endpoint in enumerate(LABELS):
            summary.append(dict(**dict(key),endpoint=endpoint,value=z[0,j],lo=low[j],hi=high[j],
                         minimum=a[:,0,j].min(),maximum=a[:,0,j].max()))
        for split,m in by.items():
            detail.append(dict(**dict(key),split=split,**dict(zip(LABELS,m[0]))))
    out=pd.DataFrame(summary)
    write(out,TAB/'replication.tsv.gz')
    write(pd.DataFrame(detail),TAB/'replication_assignments.tsv.gz')
    write(pd.DataFrame(support),TAB/'replication_counts.tsv.gz')
    write(pd.DataFrame(members),TAB/'replication_membership.tsv')
    write(pd.DataFrame(failed,columns=['split','source','depth','age','design','weight']),TAB/'replication_omitted.tsv')
    view=out.query("age=='gain' and ((source=='pooled') or depth=='depth') and design in ['difference','factorial'] "
            "and endpoint in ['p12_WT','adult_WT','adult_effect','interaction','M','H','held_K','held_R','held_A','held_ATAC']")
    print(view.pivot(index=['source','design','weight','arm'],columns='endpoint',values='value').round(3).to_string())
    # The original unweighted pooled screen is a numerical benchmark.
    prev=read(TAB/'gain_quadratic_main_effects.tsv.gz')
    for label,tag in [('case','KR'),('other','Ac')]:
        a=prev.query("arm==@label and mode=='core' and model=='raw' and endpoint=='total_adult'")
        b=view.query("source=='pooled' and weight=='raw' and arm==@tag and endpoint=='adult_effect'")
        np.testing.assert_allclose(a.value.item(),b.value.item(),atol=1.e-6)
    print('unweighted genotype means agree with merged screen')


if __name__=='__main__':run()
