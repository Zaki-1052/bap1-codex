# investigations/kinetics/evaluate.py
"""Evaluate counterexamples to a common linear maturation lag on held-out DNA data."""
from groups import *
from flows import fit,states,compare
from trajectory import margins,jack_sum

COL=['mc','hmc','total','unresolved','mean_depth']
STAGES=['P12_ctrl','P12_mut','adult_ctrl','adult_mut']
REPORT=['progress_linear','progress','h_obs','h_pred','h_error','h_resid_linear','h_resid_share','total_normal',
        'total_mutant','h_normal','h_mutant','h_control','m_control','m_obs','at74_sum_err','at74_h_err','at100_sum_err']
VERSIONS=['raw','all_unknown_h','all_unknown_m','error_control','error_missing_to_m']
PRIMARY=['at_least_20','at_least_10','at_least_30','n5_all','n10','no_mask','k4_and_ring','k4_without_ring','ac_down',
         'ac_up','no_ub_ring','atac_gain','atac_loss','ring_gain','ub_gain','h_up','h_down']


def observed(d):
    """Return four assignments x all + 19 deletions x 4 conditions x 2 sexes x quantities."""
    sample=[];counts=[];pools=[]
    for e,a in FOLDS:
        _,held=age_indices(e,a)
        q=d[(d.early==e)&(d.late==a)]
        assert not q.duplicated(['chrom','offset']).any()
        assert sorted(q.offset.unique())==sorted(held.ravel())
        z=q.set_index(['chrom','offset']).reindex(pd.MultiIndex.from_product([AUTO,held.ravel()],
              names=['chrom','offset']),fill_value=0)
        v=jack_sum(z[COL+['n']].to_numpy().reshape(19,-1)).reshape(20,4,2,-1)
        assert (v[:,:,:,5]==v[:,0,0,5,None,None]).all()
        if v[:,:,:,5].min()<20:return None
        y=v[:,:,:,:5]/v[:,:,:,5,None]
        np.testing.assert_allclose(y[:,:,:,0]+y[:,:,:,1]+y[:,:,:,3],y[:,:,:,2],atol=1.e-6)
        sample.append(y)
        counts.append(v[0,0,0,5])
        pools.append(held)
    return np.stack(sample),np.stack(pools),np.array(counts)


def correct(y,ids,version):
    """Sensitivity only. Do not use the inverse as a calibrated measurement of genomic chemistry."""
    m,h,t,u,cov=np.moveaxis(y,-1,0)
    if version in VERSIONS[:3]:
        how={'raw':'typed','all_unknown_h':'unknown_to_h','all_unknown_m':'unknown_to_m'}[version]
        return np.moveaxis(states(m,h,t,how),0,-1)
    coeff=dict(transitions())[version][ids]
    assert coeff.shape==(4,4,2,3,3)
    base=np.stack([m,h,100-m-h],axis=-1)
    corrected=np.einsum('fjask,faskl->fjasl',base,np.linalg.inv(coeff))
    check=np.einsum('fjasl,faslk->fjask',corrected,coeff)
    np.testing.assert_allclose(base,check,atol=1.e-7)
    # No clipping of out-of-range estimates. These state vectors cannot serve as trajectories.
    return corrected[:,:,:,:,[2,0,1]]


def estimate(x,kind,check=False):
    if x.min()<=0 or x.max()>=100:return {'status':'boundary or outside simplex'}
    cs,ms,ce,me=x
    v=compare(cs,ce,ms,me,kind,check)
    c=cs[2]/(100.-cs[0]); a=ce[2]/(100.-ce[0])
    s=ms[2]/(100.-ms[0]); b=me[2]/(100.-me[0])
    # Exact two-factor identity for the adult genotype difference in H.
    level=(ce[0]-me[0])*(a+b)*.5
    share=(b-a)*(100.-(ce[0]+me[0])*.5)
    assert abs(level+share-(me[2]-ce[2]))<1.e-7
    v.update(share_start=100*c,share_final=100*a,mut_share_start=100*s,mut_share_final=100*b,
             amount_h=level,composition_h=share,adult_H=me[2]-ce[2],adult_M=me[1]-ce[1],
             adult_total=ce[0]-me[0],early_H=ms[2]-cs[2],early_M=ms[1]-cs[1])
    return v


def run(d):
    models=[];inputs=[];partial=[];omitted=[]
    for (direction,name),q in d.groupby(['direction','selection']):
        if q.groupby(['early','late']).n.sum().size<4:
            models.append(dict(direction=direction,selection=name,status='missing group'))
            continue
        obj=observed(q)
        if obj is None:
            models.append(dict(direction=direction,selection=name,status='fewer than 20 windows at an omission'))
            continue
        y,ids,n=obj
        k=direction
        if k=='by_mean':k='loss' if (y[:,0,2,:,2]-y[:,0,0,:,2]).mean()<0 else 'gain'
        header=dict(direction=direction,path=k,selection=name,n_min=int(n.min()),n_max=int(n.max()))
        for j,stage in enumerate(STAGES):
            inputs.append(dict(**header,stage=stage,**dict(zip(COL,y[:,0,j].mean(axis=(0,1))))))
        for version in VERSIONS if name in PRIMARY else ['raw']:
            z=correct(y,ids,version)
            avg=z.mean(axis=(0,3))
            assert avg.shape==(20,4,3)
            out=estimate(avg[0],k,check=True)
            entry=dict(**header,version=version,**out)
            if version=='raw':
                for j,c in enumerate(AUTO):
                    v=estimate(avg[j+1],k)
                    omitted.append(dict(**header,chrom=c,**v))
                # Recompute group fit through each omission, retaining any failed solution.
                last=omitted[-19:]
                for fld in REPORT:
                    vals=np.array([out.get(fld,np.nan)]+[o.get(fld,np.nan) for o in last])
                    if np.isfinite(vals).all():
                        lo,hi=margins(vals)
                        entry[fld+'_lo']=lo
                        entry[fld+'_hi']=hi
            models.append(entry)
            if name in PRIMARY:
                for f,(e,a) in enumerate(FOLDS):
                    set0=z[f,0]
                    for label,sub in [('both',set0.mean(axis=1)),('F',set0[:,0]),('M',set0[:,1])]:
                        v=estimate(sub,k)
                        partial.append(dict(**header,version=version,early=e,late=a,sex=label,**v))
    m=pd.DataFrame(models)
    write(pd.DataFrame(inputs),OUTPUT/'endpoints.tsv',float_format='%.11g')
    write(m,OUTPUT/'comparison.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(partial),OUTPUT/'by_group.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(omitted),OUTPUT/'omissions.tsv.gz',float_format='%.10g')
    print(m.groupby(['direction','version','status'],dropna=False).size().to_string())
    a=m.query("selection in @PRIMARY and version=='raw'")
    print(a[['direction','selection','n_min','n_max','progress','total_normal','total_mutant','h_normal','h_mutant',
             'h_resid_linear','h_resid_share','h_error','at74_sum_err','at74_h_err']].round(3).to_string(index=False))


if __name__=='__main__':run(read(OUTPUT/'composition_chrom.tsv.gz'))
