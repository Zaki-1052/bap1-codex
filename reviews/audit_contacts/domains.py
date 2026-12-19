# reviews/audit_contacts/domains.py
"""Trace Fig 1C and 2E compartment targets before and after merging masked cells."""
from closed import *

def domains():
    path=lab/'hic/Homer_ref/adult_compartments.txt'
    x=pd.read_table(source(path),usecols=[1,2,3,19,20,21,22,23,24,25,27]).rename(columns={'seqnames':'chrom','p.adj':'q'})
    x=x[x.chrom.isin(chroms)].reset_index(drop=True)
    wt=[i for i in x if '/ctrl_M' in i]
    ko=[i for i in x if '/mut_M' in i]
    assert len(wt)==len(ko)==3 and (x.end-x.start).eq(25000).all()
    assert x[wt+ko].notna().all().all()
    x['ctrl']=x[wt].mean(axis=1)
    x['mut']=x[ko].mean(axis=1)
    np.testing.assert_allclose(x.mut-x.ctrl,x.Difference,atol=1e-8)
    statuses={'A_cmpt':x.ctrl>0,'B_cmpt':x.ctrl<0,
              'PC1_up':(x.Difference>0)&(x.q<.05),'PC1_down':(x.Difference<0)&(x.q<.05)}
    output={};diagnostics=[]
    good=~hit(x,mask)
    for k,flag in statuses.items():
        old=bed(dirs['1C']/(k+'.bed'))
        print(k,'merged unmatched coordinates',len(keyset(merged(x[flag]))^keyset(old)))
        assert keyset(old)==keyset(bed(dirs['compartment']/(k+'.bed')))
        assert keyset(merged(x[flag]))==keyset(old)
        A=load('1C',k)
        B=merged(x[flag&good])
        assert keyset(A)==keyset(load('compartment',k))
        assert (hit(x,A)<=hit(x,B)).all()
        diagnostics.append(dict(target=k,total=sum(flag),before_merge=sum(flag&good),after_merge=sum(hit(x,A)),
                                additional_loss=sum(flag&good&~hit(x,A))))
        output[k]=B
    return output,pd.DataFrame(diagnostics)

def main(out):
    out.mkdir(exist_ok=False)
    print(sys.version,pd.__version__,np.__version__,bf.__version__)
    B,checks=domains()
    print(checks.to_string(index=False))
    checks.to_csv(out/'mask.tsv',sep='\t',index=False)
    # Include the eight TAD x compartment cells missing from first-stage mark/loop overlap summary.
    universe=load('1C','TAD_all')
    f=pd.read_csv(source(f1/'LIVE_tad_inclusion_volcano.csv')).rename(columns={'seqnames':'chrom'})
    assert len(universe)==len(f)==4709 and keyset(f)==keyset(universe)
    a=pd.read_table(source(loop))
    arms=pd.concat([a[['chr'+k,'start'+k,'end'+k,'direction']].set_axis(cols+['direction'],axis=1) for k in ['1','2']],ignore_index=True)
    arms=arms[~hit(arms,mask)]
    old=pd.read_csv(source(f1/'F1C_overlap_enrichment.csv'))
    matrix=[]
    for mk in ['ATAC','K27ac','K27me3','K119ub','DEG','loops','TAD']:
        for sign in (['up','down','invariant'] if mk=='loops' else ['up','down']):
            name=mk+'_'+sign
            if mk in ['DEG','TAD']:
                unit={'DEG':'gene_body','TAD':'TAD'}[mk]
                u=load('1C',mk+'_all')
                keys=keyset(load('1C',name))
                choose=np.array([v in keys for v in u[cols].itertuples(index=False,name=None)])
                assert sum(choose)==len(keys)
                if mk=='TAD':assert keys==keyset(f[f.category.eq(sign)])
            elif mk=='loops':
                unit='unique_anchor'
                s={'up':'up_in_mutant','down':'down_in_mutant','invariant':'non_significant'}
                u=arms.assign(chosen=arms.direction.eq(s[sign])).groupby(cols,as_index=False).chosen.max()
                choose=u.chosen.to_numpy()
            else:
                unit='cap'
                u=geometry(tested(mk),'cap')
                choose=(u.FDR.lt(.05)&u.Fold.gt(0).eq(sign=='up')).to_numpy()
            print(name,unit,'rows',len(u),'selected',sum(choose))
            for key,target in B.items():
                panel='2E' if mk=='loops' else '1C'
                for method,group in [('prior_target',load('1C',key)),('bin_mask',target)]:
                    est=summary(name,key,unit,u,group,choose)
                    if mk=='TAD' and method=='prior_target':
                        ref=old[old['query'].eq(name)&old.target.eq(key)].iloc[0]
                        assert est['hits']==ref.observed and est['n']==ref.n_query and abs(est['log2OR']-ref.log2OR)<.0001
                    matrix.append(dict(panel=panel,method=method,**est))
    d=pd.DataFrame(matrix)
    d.to_csv(out/'domains.tsv',sep='\t',index=False)
    source(runs/'260720_Fig1_HM_in_structure/build_beds.py')
    source(runs/'261206_TAD_chr1chr2_fix/stage_tads.py')
    pd.DataFrame(manifest.items(),columns=['path','sha256']).to_csv(out/'inputs.tsv',sep='\t',index=False)

if __name__=='__main__':main(Path(sys.argv[1]))
