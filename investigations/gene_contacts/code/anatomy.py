# investigations/gene_contacts/code/anatomy.py
"""Is the reproducible part of the genotype contrast organized by genes or by positions?"""
from inputs import read,save,TRACK,TARGET
from residuals import responses
from strength import interval
import pandas as pd
import numpy as np


def detrend(x,ix):
    k=np.bincount(ix)
    assert (k>0).all()
    val=np.zeros((len(k),x.shape[1]))
    for j in range(x.shape[1]):
        val[:,j]=np.bincount(ix,weights=x[:,j])/k
    return val,x-val[ix]


def moments(t,x,method,measurement):
    chrom=t.chrom.str[3:].astype(int).to_numpy()
    cid,idx,n=np.unique(t.gene,return_inverse=True,return_counts=True)
    assert n.min()>1
    gchrom=t.drop_duplicates('gene').set_index('gene').loc[cid].chrom.str[3:].to_numpy(int)
    assert np.array_equal(gchrom[idx],chrom)
    mean,dev=detrend(x,idx)
    wt=np.ones_like(idx,dtype=float) if method=='bin' else 1/n[idx]
    # At equal gene weight sum to one per gene, otherwise each bin has mass one.
    full=np.column_stack([wt,wt*x[:,0],wt*x[:,1],wt*x[:,0]*x[:,1],
                          wt*mean[idx,0]*mean[idx,1],wt*dev[:,0]*dev[:,1],
                          wt*x[:,0]**2,wt*x[:,1]**2,wt*mean[idx,0]**2,wt*mean[idx,1]**2])
    parts=np.stack([np.bincount(chrom,weights=k,minlength=20)[1:] for k in full.T],axis=1)
    assert parts[:,0].min()>0
    s=parts.sum(axis=0)
    z=np.vstack([s,s[None,:]-parts])
    z/=z[:,0:1]
    z=z.T
    fullvar=z[3]-z[1]*z[2]
    between=z[4]-z[1]*z[2]
    within=z[5]
    np.testing.assert_allclose(fullvar,between+within,atol=1.e-10)
    assert np.min(fullvar)>0
    noise=(z[6]+z[7]-z[1]**2-z[2]**2)/2
    single=(z[8]+z[9]-z[1]**2-z[2]**2)/2
    return {'cross':fullvar,'between':between,'within':within,'share_between':between/fullvar,
            'within_share':within/fullvar,'single_between':single/noise,'batch_r':fullvar/np.sqrt(
              (z[6]-z[1]**2)*(z[7]-z[2]**2))}


def main():
    d=read(TARGET/'grid.parquet')
    state=read(TARGET/'states.parquet')
    ref=read(TARGET/'external.parquet')
    assert d[['chrom','start','gene']].equals(state[['chrom','start','gene']])
    assert d[['chrom','start','gene']].equals(ref[['chrom','start','gene']])
    key=d.groupby('gene').start.transform('size')
    present=state.ar_tpm.notna()&ref.adult_gc.notna()
    choices={'six':key>=6,'three':key>=3,'two':key>=2,'twelve':key>=12,'twenty':key>=20,
             'short':key.between(2,5),'body':(key>=6)&d.whole,'deep':(key>=6)&d.n.ge(25),
             'expression':(key>=6)&present,'exact':(key>=6)&present&state.rna_exact&ref.symbol_match}
    y=responses(d,'all')
    rows=[]
    for label,ix in choices.items():
        sub=d[ix].copy()
        use=sub[sub.groupby('gene').start.transform('size')>1]
        for method in ['gene','bin']:
            result={k:moments(use,v[use.index],method,k) for k,v in y.items()}
            for a,b in [('F','T'),('H','M'),('H','T')]:
                result[a+'-'+b]={'share_between':result[a]['share_between']-result[b]['share_between']}
            for k,parts in result.items():
                for term,arr in parts.items():
                    rows.append([label,method,len(use),use.gene.nunique(),k,term,*interval(arr)])
    table=pd.DataFrame(rows,columns=['sample','weight','bins','genes','mark','stat','mean','lo','hi'])
    save(table,'anatomy.tsv')
    print(table[table.stat.eq('share_between')].pivot(index=['sample','weight','genes','bins'],
          columns='mark',values='mean').round(3).to_string())


if __name__=='__main__':
    main()
