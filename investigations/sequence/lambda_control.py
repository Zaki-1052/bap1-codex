# investigations/sequence/lambda_control.py
"""Characterize background sequence effects in the eight adult 5mCG-positive evoC controls."""
from grid import *
from slopes import matrix,fit,verify
from scipy.stats import t as student
import re

REF=M/'biomodal/emseq/EM-seq/assets/methylation_controls.fa'
TAGS=['mc','hmc','modc']
QUANT=A/'controls/modc_quantification'
INPUT={}
VARIABLES=['M','H','total','untyped','depth']


def mark(p):
    INPUT[str(p.relative_to(P))]=hash_file(p)
    return p


def counts(meta,pairs):
    out=[]
    for k in TAGS:
        f=mark(one(QUANT,meta.sample_id+'.*CG.'+k+'_bismark.bed.gz'))
        v=read(f,header=None)
        a=v.loc[v[0]=='Enterobacteriophage_lambda_NCBI_1993-04-28.genome']
        assert (a[1]+1==a[2]).all() and np.array_equal(a[1],pairs.ravel())
        den=(a[4]+a[5]).to_numpy()
        if k=='mc':first=den
        else:np.testing.assert_array_equal(den,first)
        out.append(a[4].to_numpy())
    m,h,t=out
    u=t-m-h
    assert den.min()>0 and u.min()>=0 and (t<=den).all()
    # These empirical exclusions and denominators reproduce the current QC summaries
    # to their displayed precision. They do not purport to reconstruct vendor code.
    keep=~np.isin(pairs.ravel(),[4,7])
    assert (~keep).sum()==2
    mt=m[keep].sum()/(den-u)[keep].sum()
    ht=1-h.sum()/(den-u).sum()
    tt=t[keep].sum()/den[keep].sum()
    obs=[mt,ht,tt]
    exp=[meta.dqs_lambda_mc_sensitivity,meta.dqs_lambda_hmc_specificity,meta.dqs_lambda_modc_sensitivity]
    np.testing.assert_allclose(obs,exp,rtol=0,atol=5.01e-7)
    receipt=dict(sample_id=meta.sample_id,raw_calls=den.sum(),at4_and_7=den[~keep].sum(),
                 mod_at4_and_7=t[~keep].sum(),raw_M=m.sum()/den.sum(),raw_H=h.sum()/den.sum(),
                 raw_total=t.sum()/den.sum(),m_check=mt,h_specificity=ht,total_check=tt,
                 m_report=exp[0],h_report=exp[1],total_report=exp[2])
    return np.column_stack([m,h,t,u,den]).reshape(-1,2,5),receipt


def summary(d):
    unit=['strand','model','feature','response']
    rows=[]
    for k,f in d.groupby(unit):
        assert sorted(f.offset)==list(range(8,16))
        z=f.sort_values('offset').value.to_numpy()
        diff=z[4:]-z[:4]
        span=student.ppf(.975,3)*diff.std(ddof=1)/2
        rows.append(dict(zip(unit,k),control=z[:4].mean(),mutant=z[4:].mean(),all8=z.mean(),
                         delta=diff.mean(),lo=diff.mean()-span,hi=diff.mean()+span,
                         min_pair=diff.min(),max_pair=diff.max(),n_dyad=f.n.iloc[0]))
    return pd.DataFrame(rows)


def main():
    words,reverse,pred,_=pref.load()
    seq=''.join(mark(REF).read_text().split('>phage_lambda')[1].split('>')[0].split()).upper().encode()
    pts=np.array([m.start() for m in re.finditer(b'CG',seq)])
    assert len(seq)==48502 and len(pts)==3114
    pairs=np.column_stack([pts,pts+1])
    bio=tiles.BIO.iloc[8:]
    mark(one(A/'reports','*Summary.csv'))
    marks=[];qc=[]
    for meta in bio.itertuples():
        z,overview=counts(meta,pairs)
        marks.append(z);qc.append(overview)
    x=np.stack(marks,axis=2)
    assert x.shape==(3114,2,8,5)
    start=(pts//500)*500
    ok=(pts>=12)&(pts+1<len(seq)-12)
    ids=motifs(seq,pts,words)
    assert np.all(ids[ok]>=0)
    sel=ids[ok]
    data=[]
    subset=x[ok]
    for strand,mat,context in [('dyad',subset.sum(axis=1),pred[0,sel]),
           ('plus',subset[:,0],pred[-2,sel]),('minus',subset[:,1],pred[-1,sel])]:
        v=mat.astype(float)
        v[:,:,:4]*=100/v[:,:,4,None]
        assert np.all(np.isfinite(v))
        if strand=='dyad':
            verify(context[:225],v[:225,0,:],start[ok][:225])
        z=matrix(context,v.reshape(len(v),-1),start[ok])
        for m,k,coeff in fit(z):
            for j,r in enumerate(coeff.reshape(8,-1)):
                meta=bio.iloc[j]
                p=dict(model=m,feature=k,n=len(v),strand=strand,sample_id=meta.sample_id,
                       offset=8+j,batch=meta.batch,condition=meta.condition,sex=meta.sex)
                for field,val in zip(VARIABLES,r):data.append(dict(**p,response=field,value=val))
        np.testing.assert_allclose(v[:,:,0]+v[:,:,1]+v[:,:,3],v[:,:,2],atol=1.e-9)
    results=pd.DataFrame(data)
    detail=pd.DataFrame(qc)
    print(detail.round(6).to_string(index=False))
    write(detail,TAB/'lambda_metrics.tsv')
    write(results,TAB/'lambda_by_pool.tsv.gz')
    write(pd.DataFrame(INPUT.items(),columns=['path_under_repos','sha256']),TAB/'lambda_sources.tsv')
    sel=summary(results)
    write(sel,TAB/'lambda.tsv')
    print(sel.query("strand=='dyad' and model in ['level','common'] and feature in ['mean','A','B','TM','gc']").round(4).to_string(index=False))


if __name__=='__main__':main()
