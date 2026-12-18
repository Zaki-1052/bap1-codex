# investigations/counts/regions.py
"""Determine which archived adult contrasts can be reproduced exactly from the new counts."""
from common import *
import json,sys,argparse
sys.path.insert(0,str(R/'investigations/assay_model'))
from pilot import count_matrix,aggregate,LEG
from aggregate import values,MARKS,KEY
HERE=Path(__file__).resolve().parent
OUTDIR=HERE/'results'


def check(chroms):
    stage='adult'
    m=qc_samples().query("stage=='adult'").reset_index(drop=True)
    assert m.condition.tolist()==['control']*4+['mutant']*4
    sets={k:values(stage,k) for k in ['genes','peaks']}
    rows=[]
    results=[]
    for c in chroms:
        pos,y=count_matrix(stage,c)
        y=y[:,:,:4].copy()
        y[:,:,3]+=y[:,:,2]
        use=y[:,:,3].mean(axis=1)>=10
        for k,d in sets.items():
            t=d[d.chrom.eq(c)].copy().reset_index(drop=True)
            n,counts=aggregate(pos,y,t,use)
            assert (n>0).all() and (counts[:,:,3]>0).all()
            # Sample intervals also checked without prefix sums.
            for ix in np.random.default_rng(6381+int(c[3:])).choice(len(t),10,replace=False):
                i=(pos>=t.start.iat[ix])&(pos<t.end.iat[ix])&use
                np.testing.assert_equal(y[i].sum(axis=0),counts[ix])
            coverage=counts[:,:,3].mean(axis=1)/n
            h=dict(chrom=c,unit=k,n=len(t),ngrid=use.sum(),site_disagreement=(n!=t.num_contexts).sum(),
                   coverage_disagreement=(~np.isclose(coverage,t.mean_coverage,rtol=1.e-8,atol=1.e-8)).sum())
            v=t[['source_idx',*KEY,'analysis','num_contexts','mean_coverage','mc_delta','hmc_delta','mc_p','hmc_p','mc_q','hmc_q']].copy()
            v['unit']=k
            v['new_sites']=n;v['new_depth']=coverage
            for j,name in enumerate(['mc','hmc']):
                a=counts[:,:,j]/counts[:,:,3]
                delta=a[:,4:].mean(axis=1)-a[:,:4].mean(axis=1)
                err=np.abs(delta-t[name+'_delta'])
                h[name+'_diff']=(err>1.e-8).sum()
                h[name+'_max_pp']=100*err.max()
                h[name+'_mean_pp']=100*err.mean()
                h[name+'_RMSE_pp']=100*np.sqrt((err*err).mean())
                v['new_'+name+'_delta']=delta
                b=t[[sid+'_'+name for sid in m.sample_id]].to_numpy(float)
                for i,s in enumerate(m.sample_id):h[s+'_'+name]=int((np.abs(a[:,i]-b[:,i])>.000501).sum())
            for j,name in enumerate(MARKS):
                for i,s in enumerate(m.sample_id):v[s+'_'+name]=counts[:,i,j]
            print(c,k,*(str(h[w]) for w in ['n','site_disagreement','coverage_disagreement','mc_diff','hmc_diff','mc_max_pp','hmc_max_pp']),flush=True)
            rows.append(h)
            results.append(v)
    stem='adult' if chroms==AUTO else 'pilot'
    write(pd.DataFrame(rows),OUTDIR/f'{stem}_release_check.tsv',float_format='%.12g')
    for name,t in pd.concat(results,ignore_index=True).groupby('unit'):
        t=t.sort_values('source_idx')
        write(t,OUTDIR/f'{stem}_{name}_records.tsv.gz',float_format='%.15g')
        print(name,len(t),'disagreement n',t.new_sites.ne(t.num_contexts).sum())
        for mark in ['mc','hmc']:
            err=np.abs(t['new_'+mark+'_delta']-t[mark+'_delta'])
            print(mark,'quantiles in pp',100*np.quantile(err,[.5,.9,.99,.999,1]),'more than .1 pp',sum(err>.001),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--chroms',nargs='+',choices=AUTO,default=AUTO)
    args=p.parse_args()
    if args.chroms==AUTO:
        logs=read(OUTDIR/'aligned.tsv')
        assert logs.chrom.tolist()==AUTO
    check(args.chroms)
