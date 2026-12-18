# investigations/architecture/code/comparator.py
"""Check the independent P22 perturbation without pooling mismatched depths."""
from contact import *
def run():
    f=read('chd4_manifest.tsv')
    assert len(f)==1140 and not f[['sample','chr1','chr2']].duplicated().any()
    d,b=load()
    ma=read('matched.tsv.gz').query("form=='mid'")
    v=d.index.to_numpy()
    mask=np.zeros(N,bool);mask[v]=True
    x=axes(d).mature.to_numpy()
    stats=[];score=[]
    for label,g in f.groupby('sample'):
        raw=packed(label)
        assert raw.sum()==g.pairs.sum() and len(g)==190 and g.check_1mb.count()==37
        assert np.array_equal(g.loc[g.check_1mb.notna(),'pairs'],g.check_1mb.dropna())
        m=full(raw)
        ref=matrix_scores(m,mask)
        out=pd.DataFrame(ref,index=d.index)
        out['log_cis']=np.log2(out.w_ultra/out.w_near)
        total=g.pairs.sum();intra=g.loc[g.chr1==g.chr2,'pairs'].sum()
        stats.append([label,total,intra,intra/total])
        for key in ['all','trans','ultra','near','log_cis']:
            y=out[key]
            diff=(y.loc[ma.gain_idx].to_numpy()-y.loc[ma.loss_idx].to_numpy()).mean()
            score.append([key,label,diff,slope(z(x),y.to_numpy())])
    write(pd.DataFrame(stats,columns=['library','autosomal','cis','cis_fraction']),'chd4_depth.tsv')
    s=pd.DataFrame(score,columns=['measure','sample','paired_contrast','per_sd'])
    write(s,'chd4_samples.tsv')
    records=[]
    for measure,u in s.groupby('measure'):
        for key in ['paired_contrast','per_sd']:
            y=u.set_index('sample').loc[CHD,key].to_numpy()
            for subset,idx in [('all',np.arange(6)),('omit_lowest',np.array([1,2,4,5]))]:
                vals=y[idx]
                wt,ko=np.split(vals,2)
                records.append(dict(measure=measure,metric=key,subset=subset,control=wt.mean(),mutant=ko.mean(),**welch([wt,ko],[-1,1])))
    ans=pd.DataFrame(records)
    write(ans,'chd4_summary.tsv')
    print(ans.round(4).to_string(index=False))
if __name__=='__main__':run()
