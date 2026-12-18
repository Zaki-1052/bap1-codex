# investigations/assay_model/aggregate.py
"""Reconstruct primary regional cytosine counts from sample-level integer records."""
from pilot import *
import argparse

KEY=COLUMNS+['Annotation','name']
MARKS=['mc','hmc','modc','total_c']


def values(stage,label):
    path=LEG/f'{stage}_{label}.tsv.gz'
    settings=json.loads((LEG/f'{stage}_{label}_commands.json').read_text())['dmr']
    assert '--condition-order control mutant' in settings and '--overdispersion' not in settings
    assert '--filter-context-depth 10' in settings or '--min-coverage 10' in settings
    print(label,stage,path,hash_file(path),settings,flush=True)
    d=read(path)
    d['source_idx']=np.arange(len(d))
    d=d.loc[d.autosome].reset_index(drop=True)
    assert set(d.chrom)<=set(AUTO) and not d.duplicated(KEY).any()
    return d


def verify(d,stage,counts,sids,label):
    assert counts.shape==(len(d),8,4) and (counts>=0).all()
    assert np.all(counts[:,:,:2].sum(axis=2)<=counts[:,:,2]) and np.all(counts[:,:,2]<=counts[:,:,3])
    coverage=counts[:,:,3].mean(axis=1)/d.num_contexts
    ok=np.isclose(coverage,d.mean_coverage,rtol=1.e-8,atol=1.e-8)
    print(label,len(d),'coverage verified',int(ok.sum()),'not identical',int((~ok).sum()),flush=True)
    if not ok.all():print(d.loc[~ok,KEY+['num_contexts','mean_coverage']].head().to_string())
    assert ok.all()
    for j,mark in enumerate(['mc','hmc']):
        den=counts[:,:,3]
        s=counts[:,:,j]/den
        assert np.isfinite(s).all()
        diff=s[:,4:].mean(axis=1)-s[:,:4].mean(axis=1)
        print(mark,'max difference vs saved effect',abs(diff-d[mark+'_delta']).max())
        np.testing.assert_allclose(diff,d[mark+'_delta'],atol=1.e-9)
        for mask,key in [(slice(4),'_ctrl'),(slice(4,None),'_mut')]:
            np.testing.assert_allclose(s[:,mask].mean(axis=1),d[mark+key],atol=1.e-9)
        vals=d[[sid+'_'+mark for sid in sids]].to_numpy(float)
        assert np.max(np.abs(vals-s))<=.000501
    meta=['source_idx',*KEY,'num_contexts','mean_coverage','analysis','mc_delta','hmc_delta','mc_q','hmc_q','mc_p','hmc_p']
    colnames=[f'{s}_{mark}' for s in sids for mark in MARKS]
    x=pd.concat([d[meta],pd.DataFrame(counts.reshape(len(d),-1),columns=colnames)],axis=1)
    write(x,TAB/f'{stage}_{label}_counts.tsv.gz',float_format='%.12g')


def main(stage):
    labels=['genes','peaks']
    s=qc_samples()
    meta=s.loc[s.stage.eq(stage),['sample_id','stage','condition','sex','batch']].reset_index(drop=True)
    assert meta.condition.to_list()==['control']*4+['mutant']*4
    write(meta,TAB/f'{stage}_samples.tsv')
    d={label:values(stage,label) for label in labels}
    vals={label:np.full((len(x),8,4),-1,dtype=np.int64) for label,x in d.items()}
    log=[]
    for c in AUTO:
        pos,a=count_matrix(stage,c)
        a=a[:,:,:4].copy()
        a[:,:,3]+=a[:,:,2]
        use=a[:,:,3].mean(axis=1)>=10
        k=np.flatnonzero(use)
        cc=np.empty((len(k)+1,8,4),dtype=np.int64)
        cc[0]=0
        np.cumsum(a[use],axis=0,out=cc[1:],dtype=np.int64)
        for label,x in d.items():
            ix=np.flatnonzero(x.chrom.eq(c))
            q=x.iloc[ix]
            l=np.searchsorted(pos[k],q.start.to_numpy())
            r=np.searchsorted(pos[k],q.end.to_numpy())
            match=(r-l)==q.num_contexts.to_numpy()
            print(c,label,len(q),match.sum(),flush=True)
            if not np.all(match):
                print(q.loc[~match,KEY+['num_contexts']].head().to_string())
                raise ValueError('Context mismatch')
            cnt=cc[r]-cc[l]
            vals[label][ix]=cnt
            # Check ten randomly selected ranges per chromosome directly without prefix sums.
            sample=np.random.default_rng(9261+int(c[3:])).choice(len(q),min(10,len(q)),replace=False)
            for j in sample:
                region=(pos>=q.start.iat[j])&(pos<q.end.iat[j])&use
                assert np.array_equal(a[region].sum(axis=0),cnt[j])
            log.append(dict(chrom=c,panel=label,n=len(ix),sites=match.sum(),direct=len(sample),
                            path=str(BASE/stage/(c+'.npz')),CG=use.sum()))
        del cc,a
    write(pd.DataFrame(log),TAB/f'{stage}_agreement.tsv')
    for label in labels:verify(d[label],stage,vals[label],meta.sample_id.tolist(),label)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['P12','adult'])
    main(p.parse_args().stage)
