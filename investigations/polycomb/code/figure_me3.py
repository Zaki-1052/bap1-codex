# investigations/polycomb/code/figure_me3.py
"""Which single-file H3K27me3 reference, if any, accounts for the control trace in Fig. S5D?"""
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import spearmanr

from helpers import COLUMNS,P,R,TAB,hash_file,read,write,tracknames
from bin_tracks import grid
from anchors import HOLDOUT,clean
from figure_signals import assess,deriv
from measure import binned_average,get_signal


def paths():
    d=read(R/'results/core/reference_identity.tsv')
    f={gt:P/'sdsc/bigwigs'/f'H3K27me3{gt.capitalize()}.bw' for gt in ['ctrl','mut']}
    out=[]
    for gt,path in f.items():
        q=d[d.path.eq(str(path))].iloc[0]
        assert path.stat().st_size==q['size'] and hash_file(path)==q.sha256
        out.append(dict(group=gt,path=path,sha=q.sha256))
    write(pd.DataFrame(out),TAB/'figure_me3_input.tsv')
    return f


def match(candidates):
    coords=read(TAB/'figure_D_genomic_positions.tsv')
    best=coords.sort_values(['matched','rms_ends'],ascending=[False,True]).drop_duplicates('gene')
    curves=read(TAB/'figure_D_projected.tsv.gz')
    result=[]
    for gt,path in candidates.items():
        with pyBigWig.open(str(path)) as handle:
            for r in best.itertuples(index=False):
                coordinates=np.asarray(handle.intervals(r.chrom,int(r.left),int(r.right)+1))
                pos=(coordinates[:,0]+coordinates[:,1])*.5
                for depicted in ['ctrl','mut']:
                    view=deriv(curves[curves.locus.eq(r.gene)],depicted,'adult')
                    item=assess(view,path,(pos,coordinates[:,2]),r.left+500,r.right-500)
                    result.append(dict(file=gt,depicted=depicted,locus=r.gene,**item))
    scores=pd.DataFrame(result)
    print(scores.round(5).to_string(index=False),flush=True)
    write(scores,TAB/'figure_me3_vertices.tsv')


def compare(candidates):
    metadata=read(TAB/'plot_sources.tsv')
    frames=[]
    for row in metadata[metadata.mark.eq('me3')].itertuples(index=False):
        assert hash_file(Path(row.path))==row.sha256
        a=read(row.path,header=None,usecols=range(5),names=[*COLUMNS,'integral','height'])
        a=clean(a[a.chrom.isin(HOLDOUT)])
        z=a[a.clean&(a.end-a.start>=400)].copy()
        z['signal']=z.integral/(z.end-z.start)
        z['file']=Path(row.path).name
        z['group']=row.gt
        z['sheet']=row.sheet_rep
        frames.append(z)
    d=pd.concat(frames,ignore_index=True)
    assert d.file.nunique()==10 and d.signal.gt(0).all()
    qc=[]
    for c,ids in d.groupby('chrom').indices.items():
        z=d.iloc[ids]
        def summarize(values):
            return binned_average(values,z.start.to_numpy(),z.end.to_numpy())
        for gt,path in candidates.items():
            with pyBigWig.open(str(path)) as h:
                values,error,n=grid(h,c)
            d.loc[ids,'reference_'+gt]=summarize(values)
            for name in tracknames('me3',gt):
                v=get_signal(c,name)
                assert v.shape==values.shape
                d.loc[ids,name]=summarize(v)
                first=np.diff(values);second=np.diff(v)
                qc.append(dict(group=gt,sample=name,chrom=c,n=len(v),
                               intersection=int(np.sum((values>0)&(v>0))),union=int(np.sum((values>0)|(v>0))),
                               r=np.corrcoef(values,v)[0,1],difference=np.corrcoef(first,second)[0,1]))
    records=[]
    for name,z in d.groupby('file'):
        for gt in ['ctrl','mut']:
            for sample in ['reference_'+gt,*tracknames('me3',gt)]:
                y=z[sample]
                records.append(dict(source=name,condition=z.group.iat[0],sheet_rep=z.sheet.iat[0],
                                   measured=sample,n=len(z),rho=spearmanr(z.signal,y).statistic,
                                   r=np.corrcoef(np.log2(z.signal),np.log2(y.clip(lower=1.e-3)))[0,1]))
    v=pd.DataFrame(records)
    u=pd.DataFrame(qc)
    write(v,TAB/'figure_me3_peak_check.tsv')
    write(u,TAB/'figure_me3_grid_check.tsv')
    print(v[v.measured.str.startswith('reference')].sort_values(['measured','rho']).groupby('measured').tail(3).to_string(index=False))
    print(u.groupby(['group','sample'])[['r','difference']].mean().round(4).to_string())


if __name__=='__main__':
    files=paths()
    match(files)
    compare(files)
