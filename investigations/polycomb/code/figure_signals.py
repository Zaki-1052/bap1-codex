# investigations/polycomb/code/figure_signals.py
"""Compare S5D traces with source BigWig run midpoints and the raw H3K27me1 fragments."""
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import spearmanr

from helpers import TAB,LIB,read,write,tracknames,hash_file
from coding_counts import roster

MARKS={'me1':'k27me1','adult':'me3','ac':'ac','ub':'ub'}


def deriv(path,gt,mark):
    u=path[(path.condition==gt)&(path.assay==mark)].sort_values('part')
    assert len(u)>0
    x=np.r_[u.genomic_x0.to_numpy(),u.genomic_x1.to_numpy()]
    a=np.r_[u.y0.to_numpy(),u.y1.to_numpy()]
    # The drawing is a closed polygon. Take the upper envelope, which also
    # handles coincident endpoints at the baseline.
    y=np.max(a)-a
    grouped=pd.DataFrame(dict(x=x,y=y)).groupby('x').y.max().reset_index()
    assert grouped.x.is_monotonic_increasing and grouped.x.is_unique
    return grouped


def raw_panel(loci):
    metadata=roster('me1')
    reference={k:{} for k in loci.locus}
    chromosomes=[int(c[3:]) for c in loci.chrom]
    for row in metadata.itertuples(index=False):
        assert hash_file(row.path)==row.sha256
        table=pd.read_parquet(row.path,columns=['ch','left','span','mapq'],
                              filters=[('ch','in',chromosomes)],use_threads=False)
        for m in loci.itertuples(index=False):
            q=table[table.ch.eq(int(m.chrom[3:]))]
            a=q.left.to_numpy(dtype='i8');b=a+q.span.to_numpy(dtype='i8')
            position=np.arange(m.start,m.end,50,dtype='i8')
            for mode,include in [('all',np.ones(len(q),bool)),('map30',q.mapq.ge(30).to_numpy())]:
                first=np.sort(a[include]);last=np.sort(b[include])
                values=np.searchsorted(first,position+50)-np.searchsorted(last,position,side='right')
                assert values.min()>=0
                reference[m.locus][mode+'_'+row.condition+'_'+str(row.rep)]=values
        print('actual read windows',row.key,row.rep,row.condition,flush=True)
    return reference


def file_values(name,chrom,starts):
    rec=LIB[LIB.track==name].iloc[0]
    p=Path(rec.path)
    assert p.stat().st_size==rec['size']
    with pyBigWig.open(str(p)) as bw:
        intervals=np.asarray(bw.intervals(chrom,int(starts[0]),int(starts[-1]+50)),dtype='f8')
    a=intervals[:,0];b=intervals[:,1];v=intervals[:,2]
    assert np.array_equal(a[1:],b[:-1]) and np.all(a%50==0) and np.all(b%50==0)
    assert a[0]<=starts[0] and b[-1]>=starts[-1]+50
    y=v[np.searchsorted(b,starts,side='right')]
    return y,(a+b)/2.,v


def runs(z,starts):
    change=np.flatnonzero(z[1:]!=z[:-1])+1
    left=np.r_[starts[0],starts[change]]
    right=np.r_[left[1:],starts[-1]+50]
    return (left+right)/2.,z[np.r_[0,change]]


def compare(signal,alternative):
    assert np.max(signal)>0 and np.max(alternative)>0
    if np.ptp(alternative)==0:
        return dict(r=np.nan,diff_r=np.nan,slope=np.nan,rank=np.nan,relative_rmse=np.nan)
    return dict(r=np.corrcoef(signal,alternative)[0,1],
                diff_r=np.corrcoef(np.diff(signal),np.diff(alternative))[0,1],
                slope=signal@alternative/(alternative@alternative),
                rank=spearmanr(signal,alternative).statistic,
                relative_rmse=np.linalg.norm(signal-(signal@alternative/(alternative@alternative))*alternative)/np.linalg.norm(signal))


def assess(signal,track,runs0,left,right):
    points,heights=runs0
    inside=(points>left)&(points<right)&(heights>0)
    view=signal[(signal.x>left)&(signal.x<right)&(signal.y>.01)]
    # Internal locations are predicted from CDS alignment alone, without
    # shifting the trace to optimize agreement with any candidate library.
    assert len(view)>0
    m=np.minimum(np.searchsorted(points,view.x),len(points)-1)
    n=np.maximum(m-1,0)
    best=np.where(abs(view.x-points[m])<abs(view.x-points[n]),m,n)
    delta=abs(view.x.to_numpy()-points[best])
    match=(delta<=3)&(heights[best]>0)
    best0=best[match]
    measured=heights[best0].astype(float)
    interval=view.y.to_numpy()[match]
    out=dict(vertices=len(view),source_runs=inside.sum(),match=match.sum(),unique_runs=np.unique(best0).size,
         fraction=match.mean(),match_r=np.nan,slope_match=np.nan,absolute_error=np.nan,median_distance=np.median(delta))
    if len(measured)>2 and min(np.ptp(measured),np.ptp(interval))>0:
        slope=(measured@interval)/(measured@measured)
        out.update(match_r=np.corrcoef(interval,measured)[0,1],slope_match=slope,
                   absolute_error=np.max(abs(interval-measured*slope)))
    return out


def signals(locus,d,raw,sites):
    c=locus.chrom
    x=np.arange(locus.start,locus.end,50,dtype='i8')
    positions=x+25
    result=[];summaries=[]
    for mark,key in MARKS.items():
        names={k:name for name in ['ctrl','mut'] for k in tracknames(key,name)}
        profiles={}
        for k,condition in names.items():
            y,a,b=file_values(k,c,x)
            profiles[k]=dict(values=y,mids=a,heights=b,group=condition,kind='file')
        if mark=='me1':
            for name,obs in raw.items():
                category,group,rep=name.split('_')
                mids,heights=runs(obs,x)
                profiles[name]=dict(values=obs,mids=mids,heights=heights,group=group,kind=category)
        for where in ['ctrl','mut']:
            profile=deriv(d,where,mark)
            selection=(positions>locus.left+500)&(positions<locus.right-500)
            target=np.interp(positions,profile.x,profile.y,left=0.,right=0.)
            assert (target[selection]>0).any()
            scans=dict(profiles)
            for kind in ['file','all','map30']:
                g=[v for v in profiles.values() if v['kind']==kind and v['group']==where]
                if len(g)>1:
                    # Each source is rescaled to unit RMS before averaging.
                    # This is a shape comparator, not a depth normalization.
                    t=np.column_stack([v['values'] for v in g])
                    norm=np.sqrt(np.mean(t**2,axis=0))
                    assert np.all(norm>0)
                    signal=(t/norm).mean(axis=1)
                    a,b=runs(signal,x)
                    scans[kind+'_average']=dict(values=signal,mids=a,heights=b,group=where,kind=kind+'_average')
                    for halve in [False,True] if mark=='me1' and kind!='file' else []:
                        subset=np.arange(2,4) if halve else np.arange(2)
                        signal=(t[:,subset]/norm[subset]).mean(axis=1)
                        a,b=runs(signal,x)
                        suffix='_P78' if halve else '_P63'
                        scans[kind+suffix]=dict(values=signal,mids=a,heights=b,group=where,kind=kind+suffix)
            frame=pd.DataFrame(dict(gene=locus.locus,chrom=c,mark=mark,condition=where,start=x,
                           used=selection,profile=target))
            for name,z in scans.items():
                y=z['values'].astype(float)
                info=assess(profile,name,(z['mids'],z['heights']),locus.left+500,locus.right-500)
                stat=compare(target[selection],y[selection])
                result.append(dict(gene=locus.locus,mark=mark,displayed=where,reference=z['group'],source=name,
                    source_type=z['kind'],n_bins=selection.sum(),**info,**stat))
                frame[name]=y
            summaries.append(frame)
    return result,summaries


def main():
    loci=read(TAB/'figure_D_genomic_positions.tsv')
    loci=loci.sort_values(['matched','rms_ends'],ascending=[False,True]).drop_duplicates('gene').rename(columns={'gene':'locus'})
    assert len(loci)==3 and loci.max_end_error.max()<2. and loci.matched.eq(loci.shapes).all()
    loci['start']=np.floor(loci.left/50).astype(int)*50
    loci['end']=np.ceil(loci.right/50).astype(int)*50
    raw=raw_panel(loci)
    paths=read(TAB/'figure_D_projected.tsv.gz')
    scores=[];traces=[]
    for locus in loci.itertuples(index=False):
        d=paths[paths.locus==locus.locus]
        a,b=signals(locus,d,raw[locus.locus],loci)
        scores.extend(a)
        traces.extend(b)
    table=pd.DataFrame(scores)
    assert not table.duplicated(['gene','mark','displayed','source']).any()
    write(table,TAB/'figure_D_sources.tsv')
    write(pd.concat(traces,ignore_index=True),TAB/'figure_D_profiles.tsv.gz')
    top=table.sort_values(['fraction','r'],ascending=False).groupby(['gene','mark','displayed']).head(1)
    print(top[['gene','mark','displayed','source','vertices','source_runs','match','fraction','match_r','r','diff_r']].round(4).to_string(index=False))
    v=table[(table.mark=='me1')&(table.displayed==table.reference)].copy()
    for field in ['fraction','r','diff_r']:
        print(field,v.pivot(index='source',columns=['displayed','gene'],values=field).round(4).to_string(),flush=True)


if __name__=='__main__':
    main()
