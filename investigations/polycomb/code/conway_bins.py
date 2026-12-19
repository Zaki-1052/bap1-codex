# investigations/polycomb/code/conway_bins.py
"""Genome-wide fixed windows in mouse ESCs, independent of genotype-specific outcomes."""
from conway_manifest import *
from anchors import COLUMNS,GAPS,FA,counts,overlap_mask
from gene_sets_masks import MASKS
from regions import genes,distance_to_nearest
import pysam

WIDTH=5000
BINS=SRC/'windows.parquet'
KEYS=['wt_me3','wt_ub','wt_ac']
def peaks():
    keys=read(ROSTER).set_index('gsm')
    entries=read(TAB/'conway_peak_sources.tsv')
    classes={};listing=[]
    assert len(entries)==entries.gsm.nunique()==45
    for r in entries.itertuples():
        f=SRC/'peaks'/Path(r.file).name
        assert hash_file(f)==r.sha256
        d=read(f,header=None)
        assert d.shape==(r.n,5),(f,d.shape)
        d.columns=[*COLUMNS,'name','score']
        assert d.start.lt(d.end).all() and d.start.ge(0).all()
        assert d.score.notna().all()
        y=d[d.chrom.isin(AUTO)].copy()
        assert y.end.le(y.chrom.map(LENGTHS)).all()
        m=keys.loc[r.gsm]
        if m.cell=='wt':
            tag='wt_me3' if m.mark=='tri' else 'wt_'+m.mark
            classes[tag]=y
        listing.append(dict(gsm=r.gsm,cell=m.cell,mark=m.mark,rep=m.rep,title=r.title,n=r.n,auto=len(y),
                  median_bp=(y.end-y.start).median(),median_score=y.score.median(),min_score=y.score.min(),
                  max_score=y.score.max(),id_example=d.name.iat[0]))
    write(pd.DataFrame(listing),TAB/'conway_peaks.tsv')
    assert set(classes)==set(KEYS)
    return classes

def prepare():
    marks=peaks()
    x=[]
    with pysam.FastaFile(str(FA)) as reference:
        for c in AUTO:
            n=LENGTHS[c]//WIDTH
            stop=WIDTH*n
            # Include the following base for dyads spanning a window boundary.
            seq=reference.fetch(c,0,min(LENGTHS[c],stop+1)).upper()
            if len(seq)==stop:seq+='N'
            assert len(seq)==stop+1
            v=np.frombuffer(seq.encode(),dtype=np.uint8)
            g=v==ord('G');k=v==ord('C')
            missing=(v[:-1]==ord('N')).reshape(n,WIDTH).sum(axis=1)
            gc=(g[:-1]|k[:-1]).reshape(n,WIDTH).sum(axis=1)
            cg=(k[:-1]&g[1:]).reshape(n,WIDTH).sum(axis=1)
            a=np.arange(n)*WIDTH
            x.append(pd.DataFrame(dict(chrom=c,start=a,end=a+WIDTH,gc=gc,cg=cg,missing=missing)))
            for j in [n//10,n//2,n-1]:
                s=int(a[j]);text=seq[s:s+WIDTH]
                assert cg[j]==seq[s:s+WIDTH+1].count('CG')
                assert gc[j]==text.count('G')+text.count('C')
    d=pd.concat(x,ignore_index=True)
    d['masked']=overlap_mask(d,bed(MASKS['encode_v2']))|overlap_mask(d,bed(GAPS))|d.missing.gt(0)
    d['lab_mask']=overlap_mask(d,bed(MASKS['merged']))
    a=genes()
    d['genic']=overlap_mask(d,a)
    d['coding']=overlap_mask(d,a[a.gene_type.eq('protein_coding')])
    d['promoter']=overlap_mask(d,a.assign(start=a.tss-2500,end=a.tss+2500))
    d['island']=overlap_mask(d,read(OUT/'islands.tsv.gz'))
    for key,v in marks.items():d[key]=counts(d,v)
    d['index']=np.arange(len(d))
    d.to_parquet(BINS,index=False,compression='zstd')
    print('grid',len(d),d.masked.sum(),'sha',hash_file(BINS),flush=True)
    for width in [5,25,50,100]:
        y=aggregate(d,width=width,verify=marks)
        valid=y[~y.masked]
        print(width,len(y),'valid',len(valid),'active',valid.active.sum(),'intergenic',valid.quiet.sum(),flush=True)
        print(valid[['wt_me3','wt_ub','wt_ac']].gt(0).sum())

def aggregate(d,width,verify=None):
    multiplier=width//5
    assert width in [5,25,50,100]
    use=np.zeros(len(d),bool)
    for c,idx in d.groupby('chrom').indices.items():
        start=d.start.to_numpy()[idx]
        np.testing.assert_array_equal(start,np.arange(len(idx))*WIDTH)
        use[idx[:(len(idx)//multiplier)*multiplier]]=True
    whole=d[use]
    y=whole.iloc[::multiplier][COLUMNS].copy().reset_index(drop=True)
    y['end']=y.start+width*1000
    assert y.end.le(y.chrom.map(LENGTHS)).all()
    assert np.array_equal(whole.end.to_numpy()[multiplier-1::multiplier],y.end)
    for k in ['gc','cg','missing']:
        y[k]=whole[k].to_numpy().reshape(-1,multiplier).sum(axis=1)
    for k in ['masked','lab_mask','genic','coding','promoter','island',*KEYS]:
        y[k]=whole[k].to_numpy().reshape(-1,multiplier).any(axis=1)
    y['active']=y.wt_ac&~y.wt_me3
    y['quiet']=~y.genic&~y.wt_me3
    if verify is not None:
        for k,v in verify.items():np.testing.assert_array_equal(y[k],overlap_mask(y,v))
    return y

if __name__=='__main__':prepare()
