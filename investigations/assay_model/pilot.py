# investigations/assay_model/pilot.py
"""Identify depth and BED conventions by numerical comparison to the original P12 outputs."""
from common import *
from itertools import product
import json
TAB=Path(__file__).resolve().parent/'results'
LEG=TAB.parents[1]/'spatial/legacy'
BASE=W/'retained/quant'
FIELDS=['num_mC','num_hmC','num_modC','num_C','num_total']


def count_matrix(stage,c):
    ids=qc_samples().query('stage==@stage').sample_id
    with np.load(BASE/stage/(c+'.npz')) as h:
        assert h['fields'].tolist()==FIELDS and h['sample_id'].tolist()==ids.tolist()
        value=h['raw']
    with np.load(C/(c+'.npz')) as h:pos=h['pos']
    assert value.shape==(len(pos),8,5)
    return pos,value


def aggregate(pos,arr,r,keep,delta=0,include_end=False):
    idx=np.where(keep)[0]
    coord=pos[idx]+delta
    i=np.searchsorted(coord,r.start.to_numpy(),side='left')
    j=np.searchsorted(coord,r.end.to_numpy(),side='right' if include_end else 'left')
    cum=np.empty((len(idx)+1,*arr.shape[1:]),dtype=np.int64)
    cum[0]=0
    np.cumsum(arr[idx],axis=0,out=cum[1:],dtype=np.int64)
    return j-i,cum[j]-cum[i]


def check(stage,c):
    pos,raw=count_matrix(stage,c)
    x=read(LEG/f'{stage}_genes.tsv.gz')
    r=x.loc[x.chrom.eq(c)].reset_index(drop=True)
    rows=[]
    total=raw[:,:,2]+raw[:,:,3]
    print(stage,c,len(r),'sums',raw.sum(axis=(0,1)),flush=True)
    for depth,rule in product(['cytosine','all'],['mean10','mean_gt10','any10','all10']):
        v=total if depth=='cytosine' else raw[:,:,-1]
        use={'mean10':v.mean(axis=1)>=10,'mean_gt10':v.mean(axis=1)>10,
             'all10':v.min(axis=1)>=10,'any10':v.max(axis=1)>=10}[rule]
        for shift,closed in [(0,False),(0,True),(1,False),(1,True),(-1,False)]:
            n,y=aggregate(pos,raw,r,use,shift,closed)
            cov=y[:,:,2]+y[:,:,3]
            avg=np.divide(cov.mean(axis=1),n,out=np.full(len(n),np.nan),where=n>0)
            m=np.divide(y[:,:,0],cov,out=np.full(cov.shape,np.nan),where=cov>0)
            h=np.divide(y[:,:,1],cov,out=np.full(cov.shape,np.nan),where=cov>0)
            fields=dict(stage=stage,chrom=c,threshold=rule,depth=depth,offset=shift,closed_end=closed,n=len(n),
                        same_n=(n==r.num_contexts).sum(),same_coverage=np.isclose(avg,r.mean_coverage,atol=1e-8,rtol=1e-8).sum())
            for variant,z in [('mc',m),('hmc',h)]:
                d=z[:,4:].mean(axis=1)-z[:,:4].mean(axis=1)
                err=np.abs(d-r[variant+'_delta'].to_numpy())
                fields['same_'+variant]=np.sum(err<1.e-8)
                fields['median_error_'+variant]=np.nanmedian(err)
            rows.append(fields)
        print(depth,rule,'finished',flush=True)
    q=pd.DataFrame(rows)
    print(q.sort_values('same_coverage',ascending=False).head(9).to_string(index=False))
    write(q,TAB/f'{stage}_{c}_schema.tsv')

if __name__=='__main__':check('P12','chr19')
