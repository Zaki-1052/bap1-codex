# investigations/ring_dna/mature.py
"""Test direction and scale of cell mixture effects on the rare joint-gain regions."""
from healthy import *
sys.path.insert(0,str(R/'investigations/composition/code'))
from panel import get_grid,get_counts,focal,lab,NAMES,GEXT,CGROUPS
from scipy.sparse import csr_matrix
from scipy.optimize import linprog


def prepare(x):
    # Work only on the union of participating dyads, at fixed primary coordinates.
    grid=get_grid()
    assert len(grid)==18698755
    core,flank=focal(grid,x)
    idx=np.unique(np.r_[core.indices,flank.indices])
    mat=[w[:,idx] for w in (core,flank)]
    values=lab('mod')[idx].copy()
    reference={}
    groups=[*NAMES,*GEXT,*CGROUPS]
    for name in groups:
        a=get_counts(name)[idx].astype(float)
        assert (a[:,0]<=a[:,1]).all()
        reference[name]=a
        print(name,len(idx),int((a[:,1]>0).sum()),int(a[:,1].sum()),flush=True)
    np.testing.assert_array_equal(sum(reference[k] for k in GEXT),reference['Granule'])
    np.testing.assert_array_equal(sum(reference[k] for k in CGROUPS),reference['Granule'])
    return grid[idx],mat,values,reference


def common(w,lab_values,measurements,names,min_depth):
    source=np.stack([measurements[k] for k in names],axis=1)
    ok=(source[:,:,1]>=min_depth).all(1)&np.isfinite(lab_values).all(1)
    counts=source[ok]
    ref=100*counts[:,:,0]/counts[:,:,1]
    sub=w[:,ok]
    n=sub.getnnz(axis=1)
    sub.data=1./np.repeat(n,n)
    pred=np.column_stack([lab_values[ok],ref])
    scores=sub@pred
    scores[n==0]=np.nan
    assert np.isnan(scores).all(axis=1).sum()==(n==0).sum()
    assert np.allclose(sub.sum(1).A1,n>0)
    return scores,n


def reference_tests(x):
    p=x.panel.eq('ub')|x.panel.eq('ring')
    assert p.all() and x.ub_direction.eq('gain').all()
    primary=x.ring_direction.eq('gain')
    for panel in PANELS:
        sub=x.panel.eq(panel)
        for label,field in [('control_ac','ctrl_ac'),('P20','P20'),('P21','P21')]:
            if field=='ctrl_ac':active=x.ctrl_ac
            else:active=x[field].gt(x.loc[sub&primary,field].quantile(.8))
            pos=sub&primary
            alt=sub&x.ring_direction.eq('other')
            yield panel,label,[pos&active,pos&~active,alt&active,alt&~active]


def biology(m):
    # Mean of equal-locus summaries. Repeat the exact adult model without P12.
    assert m.shape[0]==8
    design,iv,df=model8()
    beta=iv@design.T@m
    error=np.sqrt(iv[1,1]*np.sum((m-design@beta)**2,axis=0)/df)
    h=student.ppf(.975,df)*error
    return beta[1],beta[1]-h,beta[1]+h


def model8():
    s=BIO.iloc[8:]
    z=np.column_stack([np.ones(8),s.condition.eq('mutant'),s.sex.eq('male'),s.batch.eq(2)])
    return z,np.linalg.inv(z.T@z),4


def required_shift(profile,lo,hi):
    """Find the least exchange of mass between any two mixtures of the same measured profiles."""
    # u and v are positive absolute increases and negative absolute decreases.
    # A common residual component is unconstrained. Requiring sum(u)=sum(v)<=1 suffices.
    n=profile.shape[1]
    x=np.column_stack([profile,-profile])
    gap=np.r_[np.ones(n),-np.ones(n)]
    cost=np.r_[np.ones(n),np.zeros(n)]
    fit=linprog(cost,A_ub=np.vstack([x,-x,cost]),b_ub=np.r_[hi,-lo,1],
                A_eq=gap.reshape(1,-1),b_eq=[0],bounds=(0,None),method='highs',
                options={'presolve':True})
    if fit.status==2:return None,None
    if not fit.success:raise ValueError(fit.message)
    delta=fit.x[:n]-fit.x[n:]
    y=profile@delta
    assert abs(delta.sum())<1.e-7 and np.all((lo-1.e-5<=y)&(y<=hi+1.e-5))
    return fit.fun,delta


def main():
    frame=properties()
    x=frame[frame.ring_direction.isin(['gain','other'])&frame.ub_direction.eq('gain')].copy()
    z=read(TAB/'normal_features.tsv.gz')
    assert np.array_equal(z.center,frame.center)
    x=x.assign(P20=z.P20,P21=z.P21).reset_index(drop=True)
    coordinates,mat,data,ref=prepare(x)
    output=[];positions=[];bounds=[]
    for case,markers,depth in [('GC',['Granule'],1),('GC5',['Granule'],5),('regions',GEXT,1),('classes',CGROUPS,1),
            ('six',NAMES[:6],1),('all12',NAMES,1)]:
        for i,window in enumerate(['core','flank']):
            obs,n=common(mat[i],data,ref,markers,depth)
            key=BIO.sample_id[8:].tolist()+markers
            if window=='core':
                scores=pd.DataFrame(obs,columns=key)
                positions.append(pd.concat([x[['chrom','center','panel','row','ctrl_ac','ring_direction']].assign(
                               support=case,n=n),scores],axis=1))
            for panel,label,g in reference_tests(x):
                ok=n>0
                groups=[np.flatnonzero(t&ok) for t in g]
                h=dict(panel=panel,active=label,window=window,support=case,**{f'n{j+1}':len(k) for j,k in enumerate(groups)})
                if min(map(len,groups))<5:
                    print('limited observations',h,flush=True)
                    continue
                m=np.stack([obs[t].mean(0) for t in groups])
                for name,a in contrasts(m).items():
                    b,lo,hi=biology(a[:8])
                    output.append(dict(**h,group=name,control=a[:4].mean(),mutant=a[4:8].mean(),
                             delta=b,lo=lo,hi=hi,**dict(zip(key,a))))
                if case in ['all12','six','regions','classes']:
                    for how,ix in [('dual',[0,1]),('both_panels',[0,1,2,3])]:
                        u=m[ix];point,lo,hi=biology(u[:,:8].T)
                        for meth,aa,bb in [('means',point,point),('intervals',lo,hi)]:
                            value,delta=required_shift(u[:,8:],aa,bb)
                            bounds.append(dict(**h,test=how,rule=meth,feasible=value is not None,
                                              minimum=value,**(dict(zip(markers,delta)) if value is not None else {})))
        print('completed',case,flush=True)
    stats=pd.DataFrame(output)
    write(stats,TAB/'mature_effects.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(bounds),TAB/'mature_mixture_bounds.tsv',float_format='%.10g')
    pd.concat(positions,ignore_index=True).to_parquet(TAB/'mature_cores.parquet',index=False,compression='zstd')
    print(stats.query("panel=='ub' and active=='control_ac' and window=='core' and "
          "support in ['GC','six','all12'] and group in ['both_active','both_other','ac_gap_both','ac_gap_ub']")[
          ['support','n1','n2','group','control','mutant','delta',*NAMES]].round(2).to_string(index=False))


if __name__=='__main__':main()
