# investigations/noncg/code/pilot_regions.py
"""Aggregate all supported 3-mers in each laboratory interval and flanking rings."""
import os, sys, subprocess, argparse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import h5py
from pilot_extract import TRACKS, AUT, OUT, REF, CACHE, ROOT, CTX, sha256

WORK=Path(os.environ['RAW'])/'regions'
BEDS=ROOT/'early-modality/data/PI'
PEAKS=ROOT/'mariner_hi-c/peaks'
TADS=ROOT/'mariner_hi-c/tads'
PROV=[]
FLANKS=[0,1000,5000,20000,50000,100000]
ZONES=['core','adjacent1','near1to5','local5to20','mid20to50','far50to100','center1','summit1']
CODES=np.array([i for i in range(16) if i not in (8,9,10,11)])
LABELS=[CTX[i] for i in CODES]
COLS=['chr','start','end']
def inp(p):
    PROV.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha256(p)))
    return p

def readbed(p):
    return pd.read_csv(inp(p),sep='\t',header=None,usecols=[0,1,2],names=COLS)

def n_overlaps(a,d):
    # Number of B intervals beginning before A ends, less those already ended.
    starts=np.sort(d.start.to_numpy())
    ends=np.sort(d.end.to_numpy())
    return np.searchsorted(starts,a.end,'left')-np.searchsorted(ends,a.start,'right')

def load_diff(p):
    d=pd.read_csv(inp(p),sep='\t',usecols=lambda c: c in
                  ['seqnames','start','end','Peak_Chr','Peak_Start','Peak_End','Summit_Start','Summit_End','width','FDR','Fold','Conc_ctrl','Conc_mut'])
    d=d.rename(columns={'seqnames':'chr','Peak_Chr':'chr','Peak_Start':'start','Peak_End':'end'})
    assert ((d.end-d.start+1)==d.width).all()
    assert not d.duplicated(COLS).any()
    assert d[['FDR','Fold','Conc_ctrl','Conc_mut']].notna().all().all()
    d['group']=np.select([(d.FDR<.05)&(d.Fold>0),(d.FDR<.05)&(d.Fold<0)],['up','down'],default='invariant')
    if 'Summit_Start' in d:
        d['summit0']=((d.Summit_Start-1+d.Summit_End)//2)
    return d.drop(columns=['width','Summit_Start','Summit_End'],errors='ignore')

def regions():
    # Preserve the exact BED coordinates used by the adult methylation project.
    # The corresponding DiffBind source uses closed widths, so include the alternative +1 bp region.
    ub=pd.concat([readbed(BEDS/f'adult/K119ub_fullpeak_{group}.bed').assign(group=group)
                  for group in ['up','down','invariant']],ignore_index=True)
    diff=load_diff(PEAKS/'diffbind/K119ub_diffbind_results_summit_appended_ap.txt')
    ub=ub.merge(diff,on=COLS+['group'],how='left',validate='one_to_one')
    assert ub.Fold.notna().all() and not ub.duplicated(COLS).any()
    p12=pd.concat([readbed(BEDS/f'p12/P12_H2AK119ub_{g}.bed').assign(group=g) for g in ['up','down','invariant']],ignore_index=True)
    missing=p12[COLS].isna().any(axis=1)
    print('P12 coordinate rows missing',p12.loc[missing,'group'].value_counts().to_dict())
    assert p12.loc[missing,COLS].isna().all().all()
    p12=p12[~missing].copy()
    p12[['start','end']]=p12[['start','end']].astype(int)
    print('P12 exact duplicate rows',p12.loc[p12.duplicated()].to_string(index=False))
    p12=p12.drop_duplicates()
    assert not p12.duplicated(COLS).any()
    gene=pd.read_csv(inp(OUT/'deep_gene.tsv.gz'),sep='\t',usecols=COLS+['gene_id','gene_name','strand'])
    gene['group']='gene'
    groups={'gene':gene,'K119ub':ub,'K119ub_P12':p12}
    dpaths={'GST401':PEAKS/'mecp2/MeCP2_annotated.txt',
            'GSTbroad':ROOT/'emseq-repo/data/mecp2_diffbind.txt',
            'K27ac':PEAKS/'diffbind/K27ac_diffbind_results_summit_appended_ap.txt',
            'K27me3':PEAKS/'diffbind/K27me3_diffbind_results_summit_appended_ap.txt',
            'ATAC':PEAKS/'diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt'}
    for mark,p in dpaths.items():
        d=load_diff(p)
        d.start-=1 # convert 1-based closed DiffBind coordinates
        groups[mark]=d
    cre=readbed(TADS/'cre_artifact_blacklist.bed')
    black=readbed(TADS/'mm10-blacklist.v2.bed')
    dm=pd.concat([d.assign(feature=mark) for mark,d in groups.items()],ignore_index=True)
    print(pd.crosstab(dm.feature,dm.group))
    dm=dm[dm.chr.isin(AUT)].reset_index(drop=True)
    dm['width']=dm.end-dm.start
    dm['center0']=(dm.start+dm.end)//2
    dm['row']=dm.index
    assert ((dm.start>=0)&(dm.end>dm.start)).all()
    sizes=pd.read_csv(inp(Path(str(REF)+'.fai')),sep='\t',header=None,index_col=0)[1].to_dict()
    out=[]
    for chrom,t in dm.groupby('chr',sort=False):
        t=t.copy()
        assert t.end.max()<=sizes[chrom]
        t['cre']=n_overlaps(t,cre.query('chr==@chrom'))>0
        t['black']=n_overlaps(t,black.query('chr==@chrom'))>0
        t['n_gene']=n_overlaps(t,t.query('feature=="gene"'))
        # Exposure classification is independent of methylation. Mark any overlaps within 100 kb.
        extra=t.assign(start=t.start-100_000,end=t.end+100_000)
        t['cre_100k']=n_overlaps(extra,cre.query('chr==@chrom'))>0
        t['black_100k']=n_overlaps(extra,black.query('chr==@chrom'))>0
        t['near_edge']=((t.start<100_000)|(t.end>sizes[chrom]-100_000))
        for k,u in t.groupby('feature'):
            t.loc[u.index,'n_same']=n_overlaps(u,u)-1
        t['n_same']=t.n_same.astype(int)
        for g in ('up','down','invariant'):
            t['ub_'+g]=n_overlaps(t,t.query('feature=="K119ub" and group==@g'))
        for mark in ('GST401','K27ac','K27me3','ATAC'):
            for g in ('up','down'):
                t[mark+'_'+g]=n_overlaps(t,t.query('feature==@mark and group==@g'))
        out.append(t)
    dm=pd.concat(out).sort_values('row').reset_index(drop=True)
    assert (dm.index==dm.row).all()
    print('autosomes')
    print(dm.groupby('feature')[['cre','black','cre_100k','black_100k','near_edge']].sum())
    print(pd.crosstab(dm.feature,dm.n_same>0))
    dat=OUT/'pilot_regions.tsv.gz'
    dm.to_csv(dat,sep='\t',index=False,na_rep='NA',float_format='%.12g',compression={'method':'gzip','compresslevel':3})
    pd.DataFrame(PROV).to_csv(OUT/'region_inputs.tsv',sep='\t',index=False)
    return dm

def get_windows(t,size):
    """Each window consists of one or two intervals. Zero-width intervals contribute no data."""
    start=t.start.to_numpy(np.int32)
    end=t.end.to_numpy(np.int32)
    mid=t.center0.to_numpy(np.int32)
    summit=t.summit0.fillna(-1000).to_numpy(np.int32)
    blank=np.zeros_like(mid)
    windows=[[start,end,blank,blank]]
    for lo,hi in zip(FLANKS[:-1],FLANKS[1:]):
        windows.append([start-hi,start-lo,end+lo,end+hi])
    windows.append([mid-500,mid+500,blank,blank])
    windows.append([summit-500,summit+500,blank,blank])
    windows.append([start-1,start,blank,blank]) # 1 bp sensitivity
    w=np.array(windows,dtype=np.int32).clip(0,size)
    assert w.shape==(len(ZONES)+1,4,len(t))
    assert (w[:,0,:]<=w[:,1,:]).all() and (w[:,2,:]<=w[:,3,:]).all()
    return w

def cumulate(positions,codes,values,bounds):
    # Histogram disjoint intervals split at every query endpoint.
    # Each recorded position contributes one observed site and its fraction modified.
    assert (np.diff(positions)>0).all()
    i=np.searchsorted(positions,bounds).astype(np.int32)
    assert i[0]==0 and i[-1]==len(positions)
    k=np.repeat(np.arange(len(i)-1,dtype=np.int32),np.diff(i))
    k*=17
    k+=codes
    n=np.bincount(k,minlength=(len(i)-1)*17).reshape(-1,17)[:,CODES].astype(np.int32)
    m=np.bincount(k,weights=values,minlength=(len(i)-1)*17).reshape(-1,17)[:,CODES]
    assert n.sum()==len(positions)-np.count_nonzero(codes==16)
    assert (m>=0).all() and (m<=n+1e-7).all()
    return tuple(np.vstack((np.zeros((1,len(CODES)),dtype=x.dtype),np.cumsum(x,axis=0,dtype=x.dtype))) for x in [n,m])

def window_values(v,ix):
    return (v[ix[1]]-v[ix[0]])+(v[ix[3]]-v[ix[2]])

def aggregate(chrom):
    wp=WORK/f'{chrom}.h5'
    temp=Path(os.environ['TMPDIR'])/f'regions_{chrom}.h5'
    if not (OUT/'pilot_extract_qc.tsv').is_file(): raise RuntimeError('Site-level validation is incomplete')
    t=pd.read_csv(WORK/f'{chrom}.tsv',sep='\t')
    size=int(pd.read_csv(str(REF)+'.fai',sep='\t',header=None,index_col=0).at[chrom,1])
    w=get_windows(t,size)
    tile=np.r_[np.arange(0,size,10000,dtype=np.int32),np.int32(size)]
    bounds=np.unique(np.r_[w.ravel(),tile])
    ix=np.searchsorted(bounds,w)
    tile_ix=np.searchsorted(bounds,tile)
    assert np.equal(bounds[ix],w).all() and np.equal(bounds[tile_ix],tile).all()
    rng=np.random.default_rng(330+int(chrom[3:]))
    with h5py.File(CACHE/f'{chrom}.h5','r') as src,h5py.File(temp,'w') as out:
        out.attrs['labels']=LABELS
        out.attrs['zones']=ZONES+['left1bp']
        out.attrs['source_sha']=sha256(Path(__file__))
        out.attrs['track_names']=list(TRACKS)
        out['row']=t.row.to_numpy()
        out['tiles']=tile
        checks=0
        for sample in TRACKS:
            r=src[sample]
            p,c,v=r['p'][:],r['c'][:],r['v'][:]
            n,m=cumulate(p,c,v,bounds)
            deltas={'n':n,'m':m}
            for stat,y in deltas.items():
                g=out.create_group(f'{sample}/{stat}')
                for label,idx in zip(ZONES+['left1bp'],ix):
                    x=window_values(y,idx)
                    if stat=='m':
                        assert (x>=-1e-7).all() and (x<=g.parent['n'][label][:]+1e-7).all()
                    # Float64 preserves sums of the float32 site fractions.
                    g.create_dataset(label,data=x,compression='gzip',compression_opts=1,shuffle=True)
                g.create_dataset('tiles',data=np.diff(y[tile_ix],axis=0),compression='gzip',compression_opts=1,shuffle=True)
            for i,j in zip(rng.integers(0,len(w),40),rng.integers(0,len(t),40)):
                a,b,d,e=w[i,:,j]
                lo,hi,lo2,hi2=np.searchsorted(p,[a,b,d,e])
                ctx=np.r_[c[lo:hi],c[lo2:hi2]]
                val=np.r_[v[lo:hi],v[lo2:hi2]]
                for y,weight in [(n,None),(m,val)]:
                    obs=window_values(y,ix[i,:,j])
                    expected=np.bincount(ctx,weights=weight,minlength=17)[CODES]
                    np.testing.assert_allclose(obs,expected,atol=1e-7,rtol=0)
                checks+=1
            del p,c,v,n,m,deltas
        print(chrom,'regions',len(t),'tiles',len(tile)-1,'direct tests',checks,flush=True)
    os.replace(temp,wp)

def launch(chrom):
    subprocess.run([sys.executable,__file__,'--child',chrom],check=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--child',choices=AUT)
    parser.add_argument('--regions-only',action='store_true')
    args=parser.parse_args()
    WORK.mkdir(exist_ok=True)
    if args.child:
        aggregate(args.child)
    else:
        regions_data=regions()
        for name,df in regions_data.groupby('chr'):
            df[['row','chr','start','end','center0','summit0']].to_csv(WORK/f'{name}.tsv',sep='\t',index=False)
        if not args.regions_only:
            with ThreadPoolExecutor(max_workers=args.workers) as workers:
                list(workers.map(launch,AUT))
