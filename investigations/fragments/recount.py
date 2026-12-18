# investigations/fragments/recount.py
"""Midpoint and fragment-length sensitivities at externally chosen regulatory intervals."""
from metadata import *
from argparse import ArgumentParser
import pyarrow as pa
import json
from scipy.stats import spearmanr
from measure import fetch
from datetime import datetime,timezone

DIR=RET/"counts"
DIR.mkdir(exist_ok=True)
LD=W/'retained/lineage/loci'
FD=W/'retained/development/frank'
SP=W/'retained/spatial'
FILTERS=['proper','q30','unique','short','nucleosomal','long']
HALF=[200,500,2000]
pa.set_cpu_count(1);pa.set_io_thread_count(1)

def query():
    s=pd.read_parquet(SP/'atac.parquet')
    f=pd.read_parquet(FD/'anchors.parquet')
    x=pd.read_parquet(LD/'anchors.parquet')
    frames=[]
    for name,df in [('frank',f),('lineage',x),('atac',s)]:
        assert df.index.equals(pd.RangeIndex(len(df)))
        frames.append(df[['chrom','center']].assign(source=name,i=df.index))
    p=pd.concat(frames,ignore_index=True)
    assert p.chrom.isin(AUTO).all() and (p.center>=2000).all() and (p.center+2001<=p.chrom.map(LENGTHS)).all()
    return p

def stage_data(assay):
    meta=read(DATA/"public_metadata.tsv")
    if assay=='H3K27acEarly':chosen=meta.xml_title.str.startswith("H3K27ac_early")
    elif assay=='H3K27acLate':chosen=meta.xml_title.str.startswith("H3K27ac_late")
    elif assay=='ATAC':chosen=meta.xml_title.str.startswith("ATAC_")
    else:raise ValueError(assay)
    df=meta.loc[chosen,["public_name","run_accession","age","collection_date","sex","xml_title"]].copy()
    df["gt"]=np.where(df.xml_title.str.endswith("mutant"),"mut","ctrl")
    df["assay"]=assay
    df['stage']='P12' if assay.endswith("Early") else 'adult'
    assert np.all(df.groupby(["collection_date","gt"]).size().unstack().diff(axis=1).iloc[:,1]==0)
    return df.sort_values("public_name").reset_index(drop=True)

def paths(r):
    if r.assay=="H3K27acLate":return RET/(r.run_accession+".parquet"),DATA/(r.run_accession+"_complete.json")
    return RET/'original'/(r.public_name+'.parquet'),DATA/(r.public_name+'_bam.json')

def track_names(r):
    tracks=read(R/"manifests/chromatin_tracks.tsv")
    mark="ac" if r.assay.startswith("H3K27ac") else "atac"
    return tracks.loc[tracks.mark.eq(mark)&tracks.stage.eq(r.stage)&tracks.role.eq("primary")]

def count_intervals(frag,q,seed):
    left=frag.left.to_numpy(np.int64)
    length=frag.span.to_numpy(np.int64)
    # Leftmost central base for even lengths. Query intervals are odd and centered on an actual base.
    centers=left+(length-1)//2
    quality=frag.mapq.to_numpy()
    above=(quality>=30)
    same=(left[1:]==left[:-1])&(length[1:]==length[:-1])
    assert (np.diff(left)>=0).all() and (quality[1:][same]>=quality[:-1][same]).all()
    unique=above&np.r_[~same,True]
    active=dict(proper=np.ones(len(frag),bool),q30=above,unique=unique,short=unique&(length<100),
                nucleosomal=unique&(length>=100)&(length<180),long=unique&(length>=180))
    assert np.all(active['short'].astype(int)+active['nucleosomal']+active['long']==unique)
    totals={k:int(v.sum()) for k,v in active.items()}
    values={}
    # Checking direct positions for one region in each chromosome, filter and width.
    rng=np.random.default_rng(seed)
    tests=rng.choice(q,size=len(HALF))
    for k,sel in active.items():
        pos=np.sort(centers[sel])
        for w,c in zip(HALF,tests):
            col=f"{k}_{w}"
            values[col]=(pos.searchsorted(q+w+1)-pos.searchsorted(q-w)).astype('i4')
            crude=np.sum((centers>=c-w)&(centers<=c+w)&sel)
            assert np.all(values[col][q==c]==crude)
    return values,totals

def make_one(r,p):
    src,record=paths(r)
    header=json.loads(record.read_text())
    assert hash_file(src)==header['sha256']
    name=r.public_name
    output=DIR/(name+".parquet")
    info=DIR/(name+".json")
    if info.exists():
        d=json.loads(info.read_text())
        assert d['digest']==hash_file(output) and d['src']==header['sha256']
        return d
    z=pd.read_parquet(src,columns=['ch','left','span','mapq'],use_threads=False)
    assert len(z)==header["autosomes"] and int((z.mapq>=30).sum())==header['mapq30']
    size={k:0 for k in FILTERS}
    counts={}
    for j,c in enumerate(AUTO):
        frag=z[z.ch==j+1]
        i=np.where(p.chrom==c)[0]
        center=p.center.values[i]
        values,totals=count_intervals(frag,center,11406+j)
        for k,v in totals.items():size[k]+=v
        if j==0:counts={k:np.empty(len(p),dtype='i4') for k in values}
        for k,v in values.items():counts[k][i]=v
    assert size['proper']==len(z) and size['q30']==header['mapq30']
    numeric=pd.DataFrame(counts)
    assert (numeric.min()>=0).all()
    for w in HALF:
        assert (numeric[f'unique_{w}']==numeric[[f'{x}_{w}' for x in ['short','nucleosomal','long']]].sum(axis=1)).all()
    result=pd.concat([p,numeric],axis=1)
    result.to_parquet(output,compression="zstd",index=False)
    d=dict(sample=name,src=header['sha256'],digest=hash_file(output),checks=len(AUTO)*len(HALF)*len(FILTERS),**size)
    print(datetime.now(timezone.utc).isoformat(),d,flush=True)
    info.write_text(json.dumps(d,indent=2))
    return d

def comparison(r):
    # Match each public library to laboratory plotting tracks from aggregate signal and residual patterns.
    # The position-level residual reduces shared biological signal among true replicates.
    tracks=track_names(r)
    signal=pd.read_parquet(FD/"near.parquet",columns=['index_anchor',*tracks.track])
    frame=pd.read_parquet(DIR/(r.public_name+".parquet"),filters=[("source","=","frank")])
    assert np.array_equal(frame.i,signal.index_anchor)
    signal=signal[tracks.track].to_numpy(dtype=float)
    signal=np.log1p(signal/np.mean(signal,axis=0))
    res=signal-signal.mean(axis=1)[:,None]
    out=[]
    for method in ('proper','unique'):
        y=frame[method+'_500'].to_numpy()
        y=np.log1p(y/y.mean())
        for j,s in enumerate(tracks.itertuples()):
            out.append(dict(sample=r.public_name,gt=r.gt,track=s.track,track_gt=s.condition,method=method,n=len(y),
                     pearson=np.corrcoef(signal[:,j],y)[0,1],residual=np.corrcoef(res[:,j],y)[0,1]))
    return out

def summarize(meta,stats,tag):
    s=meta.merge(pd.DataFrame(stats),left_on="public_name",right_on="sample",validate="one_to_one")
    rows=pd.DataFrame([item for r in meta.itertuples() for item in comparison(r)])
    write(s,DATA/f'{tag}_libraries.tsv')
    write(rows,DATA/f'{tag}_track_match.tsv')
    z=rows[rows.method.eq('proper')].sort_values("pearson",ascending=False)
    p=z.drop_duplicates("sample")
    second=z.groupby("sample").nth(1).set_index("sample")
    p=p.assign(next_corr=p['sample'].map(second.pearson))
    print(p[['sample','gt','track','track_gt','pearson','next_corr','residual']].round(4).to_string(index=False))
    print("unique tracks",p.track.nunique(),"out of",len(p),flush=True)

if __name__=="__main__":
    pa0=ArgumentParser()
    pa0.add_argument("--assay",choices=["H3K27acEarly","H3K27acLate","ATAC"],required=True)
    pa0.add_argument("--present",action="store_true",help="Inspect available libraries in a separate interim summary.")
    a=pa0.parse_args()
    meta=stage_data(a.assay)
    if a.present:meta=meta.loc[[paths(r)[1].exists() for r in meta.itertuples()]]
    assert len(meta)>0
    p=query()
    numbers=[make_one(r,p) for r in meta.itertuples()]
    summarize(meta,numbers,a.assay+("_interim" if a.present else ""))
