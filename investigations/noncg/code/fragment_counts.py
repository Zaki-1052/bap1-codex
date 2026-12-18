# investigations/noncg/code/fragment_counts.py
"""Recalculate the main within-library contrasts from properly paired GST fragments."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os,sys,subprocess,argparse
import pandas as pd
import numpy as np
import h5py
from pilot_extract import OUT,AUT
from extract_fragments import BASE as BAM
from atac_integration import BASE as SPATIAL
from measure import tracks
from reagent_libraries import fit

BASE=Path(os.environ['RAW'])/'frag_counts'
KEYS=['assay','group','subset','kind']
WINDOWS=['all','short','middle','long']
STAT=['unfiltered','map30','map30_unique','map30_ends']
CLASS=['all','[1,100)','[100,180)','[180,501)']

def generate():
    a=pd.read_parquet(SPATIAL/'intervals.parquet').query("assay=='atac'")
    dfs=[]
    def append(assay,grp,subset,kind,chr_,s,e):
        dfs.append(pd.DataFrame(dict(assay=assay,group=grp,subset=subset,kind=kind,chrom=chr_,start=s,end=e)))
    for group,g in a.groupby('direction'):
        for label,q in [('all',g),('isolated',g[g.isolated]),('enhancer',g[g.wt_active_enh]),('bothup',g[(g.core_hmc>0)&(g.core_mc>0)])]:
            for kind,lo,hi in [('center',-200,201),('flank',-2000,-500),('flank',501,2001)]:
                append('ATAC',group,label,kind,q.chrom,q.center+lo,q.center+hi)
    d=pd.read_parquet(OUT/'motif_matched_pairs.parquet')
    for (subset,group),g in d[d.emseq_CAother!=0].groupby(['subset','emseq_CAother']):
        if subset not in ['main','noCG','noRepeat','noGST_peak','noCG_pad100']: continue
        for tag,kind in [('CAC','center'),('CTC','flank')]:
            start=g[tag+'_start']
            append('motif','high' if group==1 else 'low',subset,kind,g.chr,start,start+200)
    t=pd.concat(dfs,ignore_index=True)
    # One fragment can contribute to several overlapping ATAC loci, as in the original interval estimator.
    t['label']=t.groupby(KEYS).ngroup()
    t=t.sort_values(['chrom','start','end']).reset_index(drop=True)
    frame=t.groupby(KEYS+['label']).agg(n_interval=('start','size'),width=('end','sum'),minus=('start','sum')).reset_index()
    frame['width']-=frame.pop('minus')
    frame.sort_values('label').to_csv(BASE/'meta.tsv',index=False,sep='\t')
    for chrom,f in t.groupby('chrom'):f[['start','end','label']].to_parquet(BASE/f'{chrom}.parquet',index=False)

def read_track(name):
    spec=pd.read_csv(BASE/'meta.tsv',sep='\t')
    total=np.zeros((len(spec),len(CLASS),len(STAT)),dtype=np.int64)
    denom=np.zeros((len(CLASS),len(STAT)),dtype=np.int64)
    with h5py.File(BAM/(name+'.h5'),'r') as f:
        assert f.attrs['gt500']==0 and f.attrs['inverted']==0 and f.attrs['zero_tlen']==0
        for chrom in AUT:
            g=f[chrom]
            start,span,q,un=[g[k][:] for k in ['start','length','mapq','unique']]
            pos=start+(span-1)//2
            # Midpoints are approximately sorted because the reads are coordinate-sorted.
            idx=np.argsort(pos,kind='stable')
            mid=pos[idx]
            intervals=pd.read_parquet(BASE/f'{chrom}.parquet')
            labels=intervals.label.to_numpy()
            left=intervals.start.to_numpy()
            right=intervals.end.to_numpy()
            a,b=[mid.searchsorted(z) for z in [left,right]]
            n=np.zeros((len(spec),len(CLASS),len(STAT)),dtype=np.int64)
            for k,length_mask in enumerate([span>0,span<100,(span>=100)&(span<180),span>=180]):
                for j,keep in enumerate([length_mask,length_mask&(q>=30),length_mask&(q>=30)&un]):
                    z=np.r_[np.int32(0),np.cumsum(keep[idx],dtype=np.int32)]
                    y=z[b]-z[a]
                    n[:,k,j]=np.bincount(labels,y,minlength=len(spec)).astype(np.int64)
                    denom[k,j]+=keep.sum()
                keep=(q>=30)&length_mask
                last=np.sort((start+span-1)[keep])
                first=start[keep]
                # A fragment contributes two end observations. Use this to check cleavage geometry.
                y=(last.searchsorted(right)-last.searchsorted(left))+(first.searchsorted(right)-first.searchsorted(left))
                n[:,k,3]=np.bincount(labels,y,minlength=len(spec)).astype(np.int64)
                denom[k,3]+=2*keep.sum()
            # Direct region-level count at 16 fixed positions per chromosome.
            for i in np.linspace(0,len(a)-1,16,dtype=int):
                lo,hi=start.searchsorted([max(0,left[i]-501),right[i]])
                p=pos[lo:hi]
                assert ((p>=left[i])&(p<right[i])).sum()==b[i]-a[i]
            assert (n[:,0,:]==n[:,1:,:].sum(1)).all()
            total+=n
        assert denom[0,0]==f.attrs['positive_tlen']
        assert denom[0,1]+f.attrs['low_mapq']==denom[0,0]
    frames=[]
    for k,cl in enumerate(CLASS):
        for j,s in enumerate(STAT):
            frames.append(spec.assign(track=name,span=cl,counting=s,n_frags=total[:,k,j],total_events=denom[k,j]))
    x=pd.concat(frames)
    x.to_csv(BASE/f'{name}.tsv',sep='\t',index=False)
    print(name,'all',denom[0,0],'unique30',denom[0,2],flush=True)

def launch(name):
    subprocess.run([sys.executable,__file__,'--child',name],check=True)

def summarize():
    meta=tracks().query("mark=='gst'")[['track','batch','replicate','stage','condition','role']]
    obs=pd.concat([pd.read_csv(BASE/f'{k}.tsv',sep='\t') for k in meta.track],ignore_index=True)
    obs=obs.merge(meta,on='track',validate='many_to_one')
    obs.to_csv(OUT/'fragment_counts.tsv.gz',sep='\t',index=False)
    obs['density']=obs.n_frags/obs.width
    group=['assay','group','subset','span','counting','track','batch','replicate','stage','condition','role']
    p=obs.pivot(index=group,columns='kind',values='density').reset_index()
    assert p[['center','flank']].notna().all().all()
    assert (p[['center','flank']]>0).all().all()
    p['log2ratio']=np.log2(p.center/p.flank)
    g=p[p.assay=='motif']
    a=p[(p.assay=='ATAC')&(p.subset=='all')]
    def difference(q,l,r,tag):
        z=q[q.group==l].set_index([c for c in group if c!='group'])
        y=q[q.group==r].set_index([c for c in group if c!='group'])
        x=(z.log2ratio-y.log2ratio).rename('log2ratio').reset_index()
        assert x.log2ratio.notna().all()
        return x.assign(group=tag)
    d=pd.concat([p,difference(g,'high','low','high_minus_low'),difference(a,'loss','other','loss_minus_other')],ignore_index=True)
    d.to_csv(OUT/'fragment_library_ratios.tsv.gz',index=False,sep='\t',na_rep='NA')
    out=[]
    for keys,z in d.groupby(['assay','group','subset','span','counting','stage']):
        subs=[('primary',z[z.role=='primary'])]
        if keys[-1]=='adult' and keys[2]=='all':subs+=list(z.groupby('batch'))
        for label,v in subs:
            out.append(dict(**dict(zip(['assay','group','subset','span','counting','stage'],keys)),batch=label,**fit(v)))
    h=pd.DataFrame(out)
    h.to_csv(OUT/'fragment_contrasts.tsv',sep='\t',index=False,float_format='%.9g',na_rep='NA')
    print(h.query("stage=='adult' and batch=='primary' and ((assay=='ATAC' and subset=='all' and group=='loss') or (assay=='motif' and subset=='main' and group=='high_minus_low'))").pivot_table(index=['assay','span'],columns='counting',values='diff_log2ratio').round(4).to_string())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--child')
    p.add_argument('--summary-only',action='store_true')
    args=p.parse_args()
    BASE.mkdir(exist_ok=True)
    if args.child:read_track(args.child)
    else:
        if not args.summary_only:
            generate()
            with ThreadPoolExecutor(args.workers) as pool:list(pool.map(launch,tracks().query("mark=='gst'").track))
        summarize()
