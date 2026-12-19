# investigations/polycomb/code/shipman_recount.py
"""Assess coverage bias at depleted H3K36me3 IP sites using matched-condition public input reads."""
from shipman_test import *
from shipman_input import DT, TARGET
from scipy.stats import t as tdist

def rates(meta,grid):
    d=meta[meta.condition.eq('QuiKO')]
    load=read(TAB/'shipman_read_sources.tsv').sort_values(['mark','rep'],ascending=[False,True])
    counts={};records=[]
    n=np.array([LENGTHS[c]//WIDTH for c in AUTO])
    start=np.cumsum(n)-n
    assert len(grid)==n.sum()
    for t in load.itertuples(index=False):
        source=PUBLIC/(t.accession+'_pairs.bin')
        data=json.loads((PUBLIC/(t.accession+'_pairs.json')).read_text())
        assert data['sha']==hash_file(source) and data['all_pairs']==TARGET
        assert data['gsm']==t.gsm and data['rep']==t.rep and data['mark']==t.mark
        pair=np.fromfile(source,DT)
        ch=pair['ch'].astype(int)-1
        window=(pair['left']+(pair['span']-1)//2)//WIDTH
        pos=start[ch]+window
        assert len(pair)==data['autosomes']
        order=np.lexsort((pair['mapq'],pair['span'],pair['left'],pair['ch']))
        dup=(pair['left'][order[1:]]==pair['left'][order[:-1]])&(pair['ch'][order[1:]]==pair['ch'][order[:-1]])&(pair['span'][order[1:]]==pair['span'][order[:-1]])
        dedup=np.empty(len(pair),dtype=bool)
        dedup[order]=np.r_[~dup,True]
        for flag,select in [('mq3',pair['mapq']>=3),('mq30',pair['mapq']>=30),('dedup',(pair['mapq']>=30)&dedup)]:
            mapped=select&(window<n[ch])
            observed=np.bincount(pos[mapped],minlength=len(grid))
            assert observed.sum()==mapped.sum()
            # Check exact bin identity in the full 19-chromosome grid.
            ii=np.flatnonzero(mapped)[::4001]
            check=grid.iloc[pos[ii]]
            np.testing.assert_array_equal(check.chrom,np.asarray(AUTO)[ch[ii]])
            np.testing.assert_array_equal(check.start,window[ii]*WIDTH)
            counts[flag,t.mark,t.rep]=observed
            records.append([t.gsm,t.accession,t.mark,t.rep,flag,len(pair),select.sum(),mapped.sum(),observed[grid.valid].sum()])
    q=pd.DataFrame(records,columns=['gsm','accession','mark','rep','definition','autosomal_pairs','used','full_bins','unmasked'])
    write(q,TAB/'shipman_read_quality.tsv')
    return counts

def estimate(a,b):
    d=np.array(a);m=np.array(b)
    effect=m.mean()-d.mean()
    variances=np.array([v.var(ddof=1)/len(v) for v in [d,m]])
    df=variances.sum()**2/(variances**2/(len(d)-1)).sum()
    half=tdist.ppf(.975,df)*np.sqrt(variances.sum())
    return [effect,effect-half,effect+half,df]

def run():
    frame=pd.read_parquet(PUBLIC/'regions.parquet',use_threads=False)
    meta=read(TAB/'shipman_sources.tsv')
    expected=read(TAB/'shipman_effects.tsv.gz')
    raw=rates(meta,frame)
    d=meta[meta.condition.eq('QuiKO')]
    available={k:g.sort_values('rep').gsm.to_list() for k,g in d.groupby('mark')}
    ref=['H3K27me3','H3K9me3']
    rows=[];summary=[]
    for name in ['intergenic','no_islands','all']:
        x=frame[frame.valid&regions(name,frame)]
        cols={k:x[v].to_numpy(float) for k,v in available.items()}
        for flag in ['mq3','mq30','dedup']:
            for mode in ['input','H3K36me3']:
                cols[flag+'_'+mode]=np.column_stack([raw[flag,mode,j][x.index] for j in [1,2,3]])
        for label in ref:
            other=next(k for k in ref if k!=label)
            for i in [0,1]:
                for adjust in ['unadjusted','gc','adjusted','nearby']:
                    weight=weight_extremes(x,cols[label][:,i],cols[other].mean(axis=1),adjust)
                    a,b=weight
                    context=dict(region=name,selector=label,rep=i+1,match=adjust,n=len(x),n_high=(a>0).sum(),n_low=(b>0).sum())
                    def readout(k):
                        values=cols[k]
                        h,l,v,omit=effects(x,weight,values)
                        for j,q in enumerate(v):
                            rows.append({**context,'assay':k,'library':j+1,'high':h[j],'low':l[j],'log_ratio':q,
                                      'nonzero_high':int((values[a>0,j]>0).sum()),'nonzero_low':int((values[b>0,j]>0).sum())})
                        return v,omit
                    published={mark:readout(mark) for mark in ['H3K36me3','H3K36me2']}
                    match=expected[(expected.region==name)&expected.condition.eq('QuiKO')&(expected.selector==label)&(expected.rep==i+1)&(expected.match==adjust)&(expected.target=='H3K36me3')]
                    assert len(match)==1
                    np.testing.assert_allclose(published['H3K36me3'][0].mean(),match.log_ratio.iloc[0])
                    for flag in ['mq3','mq30','dedup']:
                        inp,oi=readout(flag+'_input')
                        result=readout(flag+'_H3K36me3')
                        sources={'resampled':result}
                        if flag=='mq3':sources.update(published)
                        for assay,(y,oy) in sources.items():
                            e,lo,hi,df=estimate(inp,y)
                            z=(oy-oi).mean(axis=1)
                            delta=tdist.ppf(.975,len(z)-1)*np.sqrt(((z-z.mean())**2).sum()*(len(z)-1)/len(z))
                            summary.append({**context,'filter':flag,'IP':assay,'input_mean':inp.mean(),'ip_mean':y.mean(),
                                            'effect':e,'low':lo,'high':hi,'df':df,'chr_low':e-delta,'chr_high':e+delta})
    v=pd.DataFrame(summary)
    write(v,TAB/'shipman_input_effects.tsv')
    write(pd.DataFrame(rows),TAB/'shipman_input_libraries.tsv.gz')
    print(v.query("region=='intergenic' and selector=='H3K27me3' and match=='adjusted'").round(3).to_string(index=False))
if __name__=='__main__':run()
