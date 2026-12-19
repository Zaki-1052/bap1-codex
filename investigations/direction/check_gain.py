# investigations/direction/check_gain.py
"""Reconstruct the mature-reference bound and test the two classes in pilot WGBS.

Read the earlier, differently aggregated HDF5 cell measurements directly.
Use each pilot pair on coordinates shared by its two animals. Repeat the
effect over multiple definitions of control developmental change.
"""
import h5py
from mature import *
from scipy.stats import t

REFERENCE=W/'retained/atlas/dyads'
METHODS=['shared7','shared12','shared7_external','shared12_external','all_lab']
ORDERED=['K4_RING','ac_loss','both_criteria','neither']
PAIRS={1:[0,3],2:[1,2]}
FIELDS=['screen_early','screen_late','normal','mut_age','difference','P12','adult','WGBS','adult_M','adult_F',
        'WGBS_ctrl','WGBS_mut','WGBS_more5','WGBS_less5','higher5','lower5','opposite_direction']
CLI=['T','M','H','unclassified']


def cuts(q,s):
    k=q.k4_d.gt(.5)&q.k4_pool.ge(10)
    r=q.ring_d.gt(.5)&q.ring_pool.ge(10)
    a=q.ac_d.lt(-.5)&q.ac_pool.ge(10)
    assert (k&r).equals(q.flag_both) and a.equals(q.flag_ac_loss)
    base=q['gain'+s]
    return dict(K4_RING=base&k&r&~a,ac_loss=base&a&~(k&r),
                both_criteria=base&k&r&a,neither=base&~(k&r)&~a)


def sample_indices(s):
    # Recompute from the supplied sample metadata. The replicate suffix
    # is only a split at P12. It does not link to an adult animal.
    young,late=map(int,s)
    i0=1-(young-1)
    i1=1-(late-1)
    ids=np.array([[i0,i0+2],[i0+4,i0+6],[i1+8,i1+10],[i1+12,i1+14]])
    q=read(REGISTRY/'libraries.tsv')
    assert q.offset.tolist()==list(range(16))
    assert set(q.stage.iloc[ids[:2].ravel()])=={'P12'}
    assert set(q.batch.iloc[ids[2:].ravel()])=={i1+1}
    for j in [0,2]:
        assert q.condition.iloc[ids[j]].eq('control').all() and q.condition.iloc[ids[j+1]].eq('mutant').all()
    return ids


def controls(q,d,n,external_data):
    lat=d['lab'][:,:,0].astype(float)
    chrom=d['chrom'].astype('i8')
    pos=d['pos']
    ref=chrom*(1<<28)+pos
    with np.load(REFERENCE/'coordinates.npz') as g:original=g['all_cg'][g['keep']]
    i=np.searchsorted(original,ref)
    np.testing.assert_array_equal(original[i],ref)
    maps={}
    for k in ALL:
        v=[]
        for h in (0,1):
            with h5py.File(REFERENCE/f'{k}_{h}.h5','r') as handle:
                assert handle.attrs['Half']==h and handle.attrs['Category']==k
                z=handle['reads'][:]
                v.append(z[i].astype('i8'))
        a,b=(v[0]+v[1]).T
        maps[k]=np.divide(100.*a,b,out=np.full(len(i),np.nan),where=b>0)
    for j,name in enumerate(PUB):maps[name]=external_data[:,j]
    ref=read(TAB/'mature_contrasts.tsv.gz',dtype={'half':str})
    lim=read(TAB/'mature_limits.tsv.gz',dtype={'half':str})
    # Distinct implementation via row identifiers and groupby, with
    # every measurement averaged over the same eligible positions.
    check=[]
    for spec in METHODS:
        labels=[] if spec=='all_lab' else list(DEEP if spec.startswith('shared7') else ALL)
        if spec.endswith('external'):labels=labels+PUB
        source=pd.DataFrame({k:maps[k] for k in labels},index=np.arange(len(i)))
        source[SAMPLES]=lat
        source['row']=np.repeat(np.arange(len(n)),n)
        x=source.dropna().groupby('row').mean()
        values=[]
        for s in ORDER:
            f=cuts(q,s)
            group=[x[m.values[x.index]].mean() for m in [f['K4_RING'],f['ac_loss']]]
            k=sample_indices(s)
            u,v=[a[SAMPLES].to_numpy()[k].mean(1) for a in group]
            change=(u[3]-u[2])-(v[3]-v[2])
            values.append([change,*((group[0]-group[1])[labels].values)])
        core=np.mean(np.asarray(values),axis=0)
        p=ref[(ref.unit=='windows')&ref.half.eq('all')&ref.profile.eq(spec)&ref.restriction.eq('all')&ref.design.eq('separate')]
        observed=p.set_index('measure').loc[['adult',*labels],'value']
        np.testing.assert_allclose(observed.values,core,atol=1.e-7)
        if labels:
            focus=core[1:1+len([k for k in labels if k not in PUB])]
            span=np.ptp(focus)
            r=lim[(lim.unit=='windows')&lim.half.eq('all')&lim.profile.eq(spec)&lim.restriction.eq('all')&
                  lim.design.eq('separate')&lim.evidence.eq('cells')&lim.quantity.eq('excess')]
            np.testing.assert_allclose(r.value.item(),-core[0]-span,atol=1.e-7)
        check.append(dict(profile=spec,features=len(core),absolute_error_max=max(abs(observed.values-core))))
        print('checked from HDF5',spec,check[-1],flush=True)
    write(pd.DataFrame(check),TAB/'mature_verified.tsv')


def alternate(q,d,n):
    w=d['pilot'].sum(2,dtype='i8')
    rates=np.divide(100.*w[:,:,0],w[:,:,1],out=np.full(w.shape[:2],np.nan),where=w[:,:,1]>0)
    assert index('pilot')==['ctrl_3139','ctrl_3200','mut_3201','mut_3391']
    rows=np.repeat(np.arange(len(n)),n)
    tables=[]
    for s in ORDER:
        e,a=map(int,s)
        k=sample_indices(s)
        idx=PAIRS[3-a]
        observed=rates[:,idx]
        ok=np.isfinite(observed).all(1)
        def panel(flag):
            y=pd.DataFrame(d['lab'][flag,:,0],columns=SAMPLES,dtype=float)
            y[['c','m']]=observed[flag]
            y['row']=rows[flag]
            result=y.groupby('row')
            v=result.mean()
            v['n']=result.size()
            return v
        for label,mask in [('all_lab',np.ones(len(rows),bool)),('shared_pilot',ok),
                          ('shared_2',ok&(w[:,idx,1].min(1)>=2))]:
            t=panel(mask)
            z=t[SAMPLES].values
            vc,vm,ac,am=[z[:,sel].mean(1) for sel in k]
            pilot=t.m-t.c
            v=pd.DataFrame(dict(
                n=t.n,normal=ac-vc,mut_age=am-vm,difference=am-ac-vm+vc,P12=vm-vc,adult=am-ac,
                WGBS=pilot,adult_M=z[:,k[3,1]]-z[:,k[2,1]],adult_F=z[:,k[3,0]]-z[:,k[2,0]],
                WGBS_ctrl=t.c,WGBS_mut=t.m,WGBS_more5=pilot>5,WGBS_less5=pilot< -5,
                higher5=am-ac>5,lower5=am-ac< -5),index=t.index)
            if label=='all_lab':
                v=v.drop(columns=[a for a in v if a.startswith('WGBS')])
            else:assert v.WGBS.notna().all()
            columns=[k for k in v if k!='n']
            for group,flags in cuts(q,s).items():
                selection=flags.values[t.index]
                section=v[selection]
                chrom=q.chrom.iloc[section.index].values
                if not len(section):continue
                b=section.assign(chrom=chrom,windows=1).groupby('chrom',sort=False).sum().reindex(AUTO,fill_value=0)
                sums=b[columns].to_numpy(float);cnt=b.windows.values;num=b.n.values
                agg=np.concatenate([sums.sum(0,keepdims=True),sums.sum(0)-sums])
                N=np.r_[cnt.sum(),cnt.sum()-cnt]
                if N.min()==0:continue
                values=agg/N[:,None]
                for j,term in enumerate(columns):
                    head=dict(group=group,mode=label,screen=s,pair=3-a,term=term,windows=int(N[0]),
                              dyads=int(num.sum()),candidates=int(flags.sum()))
                    if term.endswith('5'):head['hits']=int(round(agg[0,j]))
                    tables.append(dict(**head,**dict(zip(['value']+[f'drop{i}' for i in range(1,20)],values[:,j]))))
    details=pd.DataFrame(tables)
    write(details,TAB/'mature_pilot_splits.tsv.gz',float_format='%.12g')
    records=[]
    cols=['value']+[f'drop{i}' for i in range(1,20)]
    for (label,j,term),h in details.groupby(['mode','pair','term']):
        for arm in ['K4_RING','ac_loss','both_criteria','neither','K4_RING_minus_ac_loss']:
            def measure(a):
                z=h[h.group.eq(a)].sort_values('screen')
                if len(z)!=2:return None
                return z[cols].to_numpy().mean(0),z.windows.min(),z.windows.max(),z.dyads.min(),z.dyads.max()
            if arm=='K4_RING_minus_ac_loss':
                va,vb=measure('K4_RING'),measure('ac_loss')
                if va is None or vb is None:continue
                x=va[0]-vb[0];lo=hi=dl=dh=None
            else:
                est=measure(arm)
                if est is None:continue
                x,lo,hi,dl,dh=est
            interval=t_critical*np.sqrt(18/19*np.sum((x[1:]-x[1:].mean())**2))
            records.append(dict(mode=label,pair=j,group=arm,term=term,estimate=x[0],low=x[0]-interval,high=x[0]+interval,
                     windows_min=lo,windows_max=hi,dyads_min=dl,dyads_max=dh))
    out=pd.DataFrame(records)
    write(out,TAB/'mature_pilot.tsv',float_format='%.10g')
    print(out[(out['mode']=='shared_pilot')&out.term.isin(['WGBS','adult','adult_M'])].round(3).to_string(index=False))


def main():
    q,d,first,n=prepare()
    external_data=external(d)
    controls(q,d,n,external_data)
    alternate(q,d,n)


if __name__=='__main__':
    t_critical=t.ppf(.975,18)
    main()
