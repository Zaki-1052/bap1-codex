# investigations/polycomb/code/provenance.py
"""Map normalized plot library numbers back to genotype-specific peak files by read-density fingerprints."""
from helpers import *
from measure import binned_average,get_signal
import re

def fingerprint(mark,label):
    primary=pd.read_csv(DPA/f'samplesheets/{label}samples_instance.csv')
    sources=list(CONS.parent.glob(f'[0-9]*{label}*treat.stringent.sort_subtracted.bed'))
    sources=[p for p in sources if 'BAP1' in p.name.upper() and 'P12' not in p.name]
    assert sources and all(Path(f).name in [p.name for p in sources] for f in primary.Peaks)
    print(mark,'sheet',len(primary),'sources',len(sources),flush=True)
    primary_map={Path(p.Peaks).name:(p.Condition,p.Replicate) for p in primary.itertuples()}
    panels=[];refs=[]
    for p in sorted(sources):
        q=read(p,header=None,usecols=range(5),names=[*COLUMNS,'integral','max_height'])
        gt='ctrl' if 'ctrl' in p.name.lower() else 'mut'
        assert 'ctrl' in p.name.lower() or 'mut' in p.name.lower()
        if p.name in primary_map:assert primary_map[p.name][0]==gt
        ref=primary_map.get(p.name,('',np.nan))[1]
        refs.append(dict(path=p,mark=mark,sheet_rep=ref,gt=gt,sha256=hash_file(p)))
        q=clean(q[q.chrom.isin(['chr1','chr2','chr5','chr8','chr16'])])
        q=q[q.clean&(q.end-q.start>=400)]
        assert (q.integral>0).all()
        q=q.assign(density=q.integral/(q.end-q.start),label=p.name,sheet_rep=ref,source_gt=gt)
        panels.append(q)
    d=pd.concat(panels,ignore_index=True)
    tr=tracknames(mark,'ctrl')+tracknames(mark,'mut')
    for k in tr:
        vals=np.empty(len(d))
        for c,ids in d.groupby('chrom').indices.items():
            q=d.iloc[ids];vals[ids]=binned_average(get_signal(c,k),q.start.to_numpy(),q.end.to_numpy())
        d[k]=vals
    rows=[]
    for f,q in d.groupby('label'):
        x=q.density.to_numpy()
        for k in tr:
            y=q[k].to_numpy()
            same=tracknames(mark,q.source_gt.iloc[0])
            # Remove the average signal across same-genotype tracks at each position, in log space.
            z=np.log2(np.maximum(1.e-3,q[same].to_numpy())).mean(axis=1)
            rows.append(dict(mark=mark,file=f,condition=q.source_gt.iloc[0],sheet_rep=q.sheet_rep.iloc[0],plot=k,n=len(q),
                 rho=st.spearmanr(x,y).statistic,r=st.pearsonr(np.log2(x),np.log2(np.maximum(1.e-3,y))).statistic,
                 residual_r=st.pearsonr(np.log2(x)-z,np.log2(np.maximum(1.e-3,y))-z).statistic))
    return pd.DataFrame(rows),pd.DataFrame(refs)
def main():
    out=[];refs=[]
    for mark,tag in [('me3','K27me3'),('ac','K27ac'),('ub','K119ub')]:
        data,source=fingerprint(mark,tag)
        out.append(data);refs.append(source)
    cols=pd.concat(out,ignore_index=True)
    write(pd.concat(refs,ignore_index=True),TAB/'plot_sources.tsv')
    write(cols,TAB/'plot_correlations.tsv')
    best=cols.sort_values('rho',ascending=False).groupby('plot').head(1).sort_values('plot').copy()
    nextbest=cols.sort_values('rho',ascending=False).groupby('plot').nth(1).set_index('plot')
    best['second']=best['plot'].map(nextbest.rho)
    best['margin']=best.rho-best.second
    best['reciprocal']=best.index.isin(cols.sort_values('rho',ascending=False).groupby('file').head(1).index)
    best['genotype_matches']=[f'_{v.condition}_' in v.plot for v in best.itertuples()]
    print(best[['plot','file','sheet_rep','rho','residual_r','second','margin','reciprocal','genotype_matches']].round(3).to_string(index=False))
    write(best,TAB/'plot_best.tsv')
if __name__=='__main__':main()
