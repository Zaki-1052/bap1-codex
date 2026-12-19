# investigations/polycomb/code/figure_loci.py
"""Locate the three S5D panels by matching coding exons without fitting any chromatin signal."""
import csv
from itertools import combinations

import numpy as np
import pandas as pd

from gene_sets import SOURCES
from helpers import TAB,hash_file,read,write

GENES=['Reck','Plxnb1','Elovl2']


def exons():
    names=['chrom','start','end','transcript','score','strand','coding_left','coding_right','color','count','widths','starts']
    path=SOURCES['curated']
    print('RefSeq',path,hash_file(path),flush=True)
    data=pd.read_csv(path,header=None,sep='\t',names=names)
    assert data.shape[1]==12
    ref=read(TAB/'h3k27me1_examples.tsv')
    out=[]
    for gene in GENES:
        r=ref[ref.symbol.eq(gene)].iloc[0]
        t=data[data.chrom.eq(r.chrom)&data.start.lt(r.end)&data.end.gt(r.start)&data.transcript.str.startswith('NM_')]
        assert len(t)>0
        for row in t.itertuples(index=False):
            left=row.start+np.asarray([int(x) for x in row.starts.split(',') if x])
            right=left+np.asarray([int(x) for x in row.widths.split(',') if x])
            assert left[0]==row.start and right[-1]==row.end and len(left)==row.count
            assert np.all(right[:-1]<=left[1:])
            for i,(a,b) in enumerate(zip(left,right)):
                begin=max(a,row.coding_left);end=min(b,row.coding_right)
                if begin<end:
                    out.append(dict(gene=gene,transcript=row.transcript,chrom=row.chrom,strand=row.strand,
                                    exon=i,start=a,end=b,cds_start=begin,cds_end=end,center=(begin+end)/2))
    return pd.DataFrame(out)


def points():
    vectors=read(TAB/'figure_s5_vectors.tsv.gz')
    lines=read(TAB/'figure_D_intervals.tsv')
    reference=[]
    for gene in GENES:
        q=lines[lines.locus.eq(gene)]
        assert len(q)==8 and q.bar5k.nunique()==1
        mid=vectors.x0+vectors.width/2
        x=vectors[vectors.y0.between(538,549)&vectors.height.between(3,4)&vectors.fill.eq('0,0,0')&
                  mid.between(q.x0.min(),q.x1.max())]
        x=x.sort_values('x0').reset_index(drop=True)
        assert len(x)>4 and not x.x0.duplicated().any()
        positions=x[['j','x0','x1']].copy()
        positions['center']=(positions.x0+positions.x1)/2
        yield gene,positions,q


def align(annotation,graphic,scale):
    # The 5-kb bar provides a rough scale. Use only coding segment centers to
    # estimate the x coordinate; keep both boundaries as an independent check.
    ref=annotation.center.to_numpy()
    x=graphic.center.to_numpy()
    predictions=[]
    for i,j in combinations(range(len(ref)),2):
        if ref[j]-ref[i]<5000:
            continue
        diff=(ref[j]-ref[i])/scale
        left=np.arange(len(x))
        right=np.searchsorted(x,x+diff)
        for cols in [right,right-1]:
            allow=(cols<len(x))&(cols>left)
            u=left[allow];v=cols[allow]
            beta=(ref[j]-ref[i])/(x[v]-x[u])
            near=(np.abs(beta/scale-1)<.07)
            for k,b in zip(u[near],beta[near],strict=True):
                predictions.append((ref[i]-b*x[k],b))
    assert predictions
    params=np.asarray(predictions)
    estimates=(ref[None,:]-params[:,0,None])/params[:,1,None]
    r=np.minimum(np.searchsorted(x,estimates),len(x)-1)
    l=np.maximum(r-1,0)
    choice=np.where(np.abs(x[r]-estimates)<np.abs(x[l]-estimates),r,l)
    error=np.abs(x[choice]-estimates)*params[:,1,None]
    rank=np.lexsort((np.minimum(error,5.).sum(axis=1),-np.sum(error<5.,axis=1)))
    best=rank[0]
    use=error[best]<5.
    selected=choice[best]
    assert use.sum()>=4 and len(np.unique(selected[use]))==use.sum()
    slope,intercept=np.polyfit(x[selected[use]],ref[use],1)
    construction=intercept+slope*x[selected]
    assigned=graphic.iloc[selected].reset_index(drop=True)
    details=annotation.reset_index(drop=True).copy()
    details['shape']=assigned.j
    details['position']=construction
    details['left_error']=intercept+slope*assigned.x0-details.cds_start
    details['right_error']=intercept+slope*assigned.x1-details.cds_end
    details['center_error']=details.position-details.center
    details['used']=use
    both=details[use][['left_error','right_error']].to_numpy()
    return dict(slope=slope,intercept=intercept,scale_bar=scale,
                exon_count=len(ref),shapes=len(graphic),matched=use.sum(),tested=len(predictions),
                center_max=details.center_error[use].abs().max(),max_end_error=np.max(np.abs(both)),
                rms_ends=np.sqrt(np.mean(both**2))),details


def main():
    annotation=exons()
    records=[];examples=[];pieces=[]
    trace=read(TAB/'figure_D_paths.tsv.gz')
    for gene,d,ref in points():
        scale=ref.bp_per_point.iat[0]
        print(gene,'drawn coding exons',len(d),'scale bar',scale,flush=True)
        for name,f in annotation[annotation.gene.eq(gene)].groupby('transcript'):
            entry,part=align(f,d,scale)
            records.append(dict(gene=gene,transcript=name,chrom=f.chrom.iat[0],**entry,
                   left=entry['intercept']+entry['slope']*ref.x0.min(),
                   right=entry['intercept']+entry['slope']*ref.x1.max()))
            examples.append(part)
            print(gene,name,entry,flush=True)
    coverage=pd.DataFrame(records)
    write(coverage,TAB/'figure_D_genomic_positions.tsv')
    write(pd.concat(examples,ignore_index=True),TAB/'figure_D_exons.tsv')
    # Retain all agreements. For the working map prefer the greatest number
    # of matched coding centers, then the smallest independent boundary error.
    chosen=coverage.sort_values(['matched','rms_ends'],ascending=[False,True]).drop_duplicates('gene')
    assert len(chosen)==3
    for row in chosen.itertuples(index=False):
        d=trace[trace.locus.eq(row.gene)].copy()
        for k in ['x0','x1']:
            d['genomic_'+k]=row.intercept+row.slope*d[k]
        pieces.append(d)
        for (mark,gt),q in d.groupby(['assay','condition']):
            delta=q.genomic_x1-q.genomic_x0
            useful=delta.abs()[(delta.abs()>0)&(delta.abs()<200)]
            print(row.gene,mark,gt,'directions',int((delta>0).sum()),int((delta<0).sum()),
                  'discretization bp',np.round(np.quantile(useful,[0,.1,.5,.9,1]),2),flush=True)
    write(pd.concat(pieces,ignore_index=True),TAB/'figure_D_projected.tsv.gz')


if __name__=='__main__':
    main()
