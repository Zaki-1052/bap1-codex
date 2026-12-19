# investigations/polycomb/code/k36counts.py
"""Use the archived DiffBind count matrices at positions near H2AK119ub summits and inside genes."""
from anchors import *
from legacy import SRC
from measure import BASE

COUNTS={
  'k36me2':DPA/'H3K36me2/260221_H3K36me2_summits/260221_H3K36me2_summits_normalized_counts.csv',
  'k36me2full':DPA/'H3K36me2/260221_H3K36me2_nosummits/260221_H3K36me2_nosummits_normalized_counts.csv',
  'k36me3':RET/'k36me3_dba.tsv.gz',
  'object':M/'peaks/H3K36me3/all/diffbind_H3K36me32_all_object.rds',
}
def read_dba(key):
    if key=='k36me3':
        x=read(COUNTS[key])
        offset=13
    else:
        x=pd.read_csv(COUNTS[key],index_col=0).rename(columns={'seqnames':'chrom'})
        x['start']-=1
        assert (x.end-x.start==x.width).all()
        offset=0
    cols=[f'S{offset+i}{gt}{(i+1)//2}' for i,gt in zip(range(1,13),['ctrl','mut']*6)]
    assert x.columns[-12:].tolist()==cols
    assert np.isfinite(x[cols]).all().all() and x[cols].min().min()>=0
    if key!='k36me2full':
        db=read(SRC['me3' if offset else 'me2']).rename(columns={'seqnames':'chrom'})
        db['start']-=1
        joined=x.merge(db[COLUMNS+['Fold','FDR']],on=COLUMNS,how='inner',validate='one_to_one')
        u=joined[cols].to_numpy()
        fold=np.log2((u[:,1::2].mean(axis=1)+.1)/(u[:,::2].mean(axis=1)+.1))
        print(key,len(x),'match with legacy',len(joined),'of',len(db),
              'Spearman reported',st.spearmanr(joined.Fold,fold).statistic,'strong sign errors',sum((joined.FDR<.05)&(joined.Fold*fold<0)))
        assert len(joined)>.99*len(db) and st.spearmanr(joined.Fold,fold).statistic>.95
    x=clean(x[x.chrom.isin(AUTO)])
    x=x[x.clean].copy()
    x['mid']=(x.start+x.end-1)//2
    return x,cols

def addcounts(q,db,cols,key):
    # A peak is assigned once per query if its midpoint is inside. No peak = no observation.
    n=np.zeros(len(q),int)
    sums=np.zeros((len(q),12),float)
    for c,i in q.groupby('chrom').indices.items():
        d=db[db.chrom==c].sort_values('mid')
        pos=d.mid.to_numpy()
        cum=np.vstack([np.zeros(len(cols)),d[cols].to_numpy().cumsum(axis=0)])
        l,r=np.searchsorted(pos,[q.start.to_numpy()[i],q.end.to_numpy()[i]])
        n[i]=r-l
        sums[i]=cum[r]-cum[l]
        j=i[len(i)//2]
        use=(d.mid>=q.start.iloc[j])&(d.mid<q.end.iloc[j])
        np.testing.assert_allclose(sums[j],d.loc[use,cols].sum().to_numpy(),rtol=1e-6,atol=1e-5)
    assert sums.min()>-1e-6
    sums=np.maximum(sums,0)
    out={key+'_n':n}
    for name,v in [('nos8',np.array([0,1,2,4,5])),('six',np.arange(6))]:
        if key=='k36me3' and name=='nos8':continue
        a=sums[:,::2][:,v]
        b=sums[:,1::2][:,v]
        old=np.log2((b.mean(axis=1)+.5)/(a.mean(axis=1)+.5))
        new=(np.log2(b+1)-np.log2(a+1)).mean(axis=1)
        out[key+'_'+name+'_ratio']=np.where(n>0,old,np.nan)
        out[key+'_'+name+'_log']=np.where(n>0,new,np.nan)
    df=pd.DataFrame(out)
    for j,col in enumerate(cols):df[key+'_'+col]=sums[:,j]
    return df

def main():
    write(pd.DataFrame([dict(tag=k,path=p,bytes=p.stat().st_size,sha256=hash_file(p)) for k,p in COUNTS.items()]),TAB/'k36count_inputs.tsv')
    panels={a:pd.read_parquet(RET/f'{a}_anchor.parquet',use_threads=False) for a in ['ub','ac','genes']}
    for k in ['ub','ac']:panels[k]=center_window(panels[k],4001)
    q=pd.concat([v[['landmark',*COLUMNS]] for v in panels.values()],ignore_index=True)
    values=[q]
    for k in ['k36me2','k36me2full','k36me3']:
        z,cols=read_dba(k)
        r=addcounts(q,z,cols,k)
        print(k,len(r),int((r[k+'_n']>0).sum()),flush=True)
        values.append(r)
    v=pd.concat(values,axis=1)
    assert v.landmark.is_unique
    v.to_parquet(RET/'count_positions.parquet',index=False,compression='zstd')
if __name__=='__main__':main()
