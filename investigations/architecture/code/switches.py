# investigations/architecture/code/switches.py
"""Check the previously reported marked A-to-B subset on external trajectories."""
from maturation import *
from itertools import product

def run():
    f=pd.read_parquet(WORK/'retained/contacts/pc1_bins.parquet',use_threads=False)
    w=read('wide_profiles.tsv.gz').set_index('index')
    f=f[f.clean&f.both].copy()
    f['idx']=centered(f,f.start)
    f=f.join(w[['mature','h_age','valid']],on='idx')
    f['down']=(f.mature<0)&(f.h_age<0)
    both=np.isfinite(f.mature)&np.isfinite(f.h_age)
    print('clean whole cohort',f.flip.sum(),'both reference values',(both&f.flip).sum())
    q=f[both].copy()
    out=[]
    for label,d in [('all',q),('strict',q[q.valid.eq(True)])]:
        y=d[d.flip]
        for k,sel in [('total',np.ones(len(y),bool)),('reference_down',y.down),('other',~y.down),('reference_up',(y.mature>0)&(y.h_age>0))]:
            x=y[sel]
            out.append(dict(mask=label,selection=k,bins=len(x),regions=x.idx.nunique(),retained=x.in_A.sum(),
              higher=x.held.sum(),mean_reference=x.mature.mean(),early=x.P13_change.mean(),adult=x.adult_change.mean(),interaction=x.did.mean()))
    print(pd.DataFrame(out).to_string(index=False))
    write(pd.DataFrame(out),'switch_counts.tsv')
    data=q[LIB].to_numpy().reshape(len(q),4,3)
    down=q.down.to_numpy()
    chrom=pd.get_dummies(q.chrom,dtype=float).to_numpy()
    rng=np.random.default_rng(6218)
    draws=rng.multinomial(19,np.repeat(1/19,19),2000)
    rows=[];boots=[]
    for sel in product(range(3),repeat=4):
        obs=data[:,np.arange(4),sel]
        selected=np.round((data.sum(axis=2)-obs)/2,6)
        eligible=(selected[:,0]>0)&(selected[:,2]<0)
        early=obs[:,1]-obs[:,0]
        adult=obs[:,3]-obs[:,2]
        y=np.column_stack([early,adult,adult-early,obs[:,3]>0,obs[:,3]-obs[:,2]>.2,obs[:,2]-obs[:,0]])
        boot=[]
        for mask,label in [(eligible&down,'reference_down'),(eligible&~down,'other')]:
            rows.append([*sel,label,mask.sum(),*y[mask].mean(axis=0)])
            boot.append(draws@(chrom[mask].T@y[mask])/(draws@chrom[mask].sum(axis=0))[:,None])
        boots.append(boot[0]-boot[1])
    obs=['early_control','early_mutant','adult_control','adult_mutant']
    metrics=['early','adult','interaction','retained','higher','development']
    v=pd.DataFrame(rows,columns=[*obs,'selection','n',*metrics])
    write(v,'switch_folds.tsv')
    a,b=[v[v.selection==k].set_index(obs)[metrics] for k in ('reference_down','other')]
    diff=a-b
    ci=np.quantile(np.stack(boots).mean(axis=0),[.025,.975],axis=0)
    ans=pd.DataFrame(dict(down=a.mean(),other=b.mean(),difference=diff.mean(),min_fold=diff.min(),max_fold=diff.max(),chr_lo=ci[0],chr_hi=ci[1]))
    print(ans.round(4).to_string())
    write(ans.reset_index(names='quantity'),'switch_difference.tsv')
if __name__=='__main__':run()
