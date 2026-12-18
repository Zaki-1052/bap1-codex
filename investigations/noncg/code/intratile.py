# investigations/noncg/code/intratile.py
"""Sequence selectivity of intratile GST redistribution.

The primary comparison is between high and low deciles of non-CAC CA
change in 10 kb tiles. Neither the GST data nor any CAC call enters the
selector. The model uses fixed sequence counts in all genomic subtiles.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os,sys,subprocess,argparse
import numpy as np
import pandas as pd
import pysam,h5py
from pilot_extract import CODE,encode,REF
from pilot_regions import LABELS,CODES,AUT,OUT
from panel_features import get_frame
from measure import tracks,get_signal

DEST=Path(os.environ['RAW'])/'intratile'
MOTIFS=LABELS+['CG']
WIDTHS=[100,200,500]
SELECTORS=['emseq_CAother','wgbs_CAother','emseq_CA','wgbs_CA']
def selected_tiles():
    keys=['chr','row','start','end','width','signal_ok','ncg','cg_coverage','fold5','GCpct','nref','n_gc_base']
    keys+=['n_'+k for k in LABELS]
    keys+=[s+'_diff' for s in SELECTORS]
    keys+=[m+'_'+c+'_min' for m in ['emseq','wgbs'] for c in ['CA','CAC','CC','CAother']]
    a=get_frame('tile',keys)
    selected=[]
    for name in SELECTORS:
        m=name.split('_')[0]
        x=a[name+'_diff']
        good=a.signal_ok&(a.width==10000)&(a.ncg>=10)&(a.cg_coverage>=.7)&x.notna()
        # Use only total CA, non-CAC CA and CC depth to set eligibility for the primary selector.
        # The CAC measurement is withheld from the CA-other selection.
        if m=='emseq': good&=(a.emseq_CA_min>=50)&(a.emseq_CAother_min>=25)&(a.emseq_CC_min>=25)
        else: good&=(a.wgbs_CA_min>=10)&(a.wgbs_CAother_min>=5)&(a.wgbs_CC_min>=5)
        cut=x[good].quantile([.1,.9]).to_numpy()
        a[name]=np.select([good&(x<=cut[0]),good&(x>=cut[1])],[-1,1],default=0).astype(np.int8)
        selected.append(dict(selector=name,n_eligible=good.sum(),lower=cut[0],upper=cut[1],n_low=(a[name]<0).sum(),n_high=(a[name]>0).sum()))
    s=pd.DataFrame(selected)
    print(s.to_string(index=False))
    s.to_csv(OUT/'intratile_selection.tsv',sep='\t',index=False)
    return a.loc[(a[SELECTORS]!=0).any(axis=1)].reset_index(drop=True)

def raw_motifs(chrom,df):
    # The 100-bp bins divide each of the 10-kb intervals without overlap.
    # The cytosine determines inclusion for CH and the + strand C determines a CG dyad's bin.
    with pysam.FastaFile(str(REF)) as fa: text='NN'+fa.fetch(chrom).upper()+'NN'
    seq=CODE[np.frombuffer(text.encode('ascii'),np.uint8)]
    a=df.start.to_numpy(dtype='i4')
    out=np.zeros((len(a),100,13),dtype='i2')
    for lo in range(0,len(a),200):
        starts=a[lo:lo+200]
        pp=starts[:,None]+np.arange(10000,dtype='i4')[None,:]
        pp=pp.ravel()
        s=seq[pp+2]
        i=np.flatnonzero((s==1)|(s==2)).astype(np.int32)
        coding=encode(seq,pp[i])
        q=np.bincount((i//100)*17+coding,minlength=len(starts)*100*17).reshape(len(starts),100,17)
        out[lo:lo+len(starts),:,:12]=q[:,:,CODES]
        out[lo:lo+len(starts),:,-1]=((s==1)&(seq[pp+3]==2)).reshape(len(starts),100,100).sum(2)
    assert np.array_equal(out.sum(1)[:,-1],df.nref.to_numpy())
    assert np.array_equal(out.sum(1)[:,:12],df[['n_'+x for x in LABELS]].to_numpy())
    return out

def track_table():
    p=tracks()
    return p[(p.mark=='gst')|((p.stage=='adult')&p.mark.isin(['atac','ub','ac','me3','k36me2'])&(p.role=='primary'))].reset_index(drop=True)

def raw_signals(chrom,df,meta):
    # Samples with no data at a tile are excluded for all comparisons.
    v=np.zeros((len(df),100,len(meta)),dtype='f4')
    idx=df.start.to_numpy(dtype='i4')[:,None]//50+np.arange(200,dtype='i4')[None,:]
    for j,track in enumerate(meta.track):
        y=get_signal(chrom,track)[idx]
        v[:,:,j]=y.reshape(len(df),100,2).mean(2)
    return v

def moments(x,y,mask):
    # Center at each genomic tile independently. A single eligible segment gives no contrast.
    valid=mask.sum(1)>1
    xx=x[valid].astype('f8')
    yy=y[valid].astype('f8')
    include=mask[valid]
    def within(a):
        ave=(a*include[:,:,None]).sum(axis=1)/include.sum(1)[:,None]
        z=(a-ave[:,None,:])[include]
        assert np.all(np.abs(z.mean(axis=0))<1e-9)
        return z
    xx=within(xx);yy=within(yy)
    return xx.T@xx,xx.T@yy,valid.sum(),include.sum()

def run(chrom):
    d=pd.read_parquet(DEST/'chosen.parquet',filters=[('chr','=',chrom)])
    assert ((d.start%10000==0)&(d.end-d.start==10000)).all()
    meta=track_table()
    x0=raw_motifs(chrom,d)
    obs=raw_signals(chrom,d,meta)
    means=obs.mean(1,dtype='f8')
    # For robustness also retain fitted moments on nominal log2(signal+0.25).
    assay_masks={'all_assays':np.ones(len(meta),dtype=bool),'gst_only':(meta.mark=='gst').to_numpy()}
    arrays={}
    records=[]
    for group,columns in assay_masks.items():
        valid=(means[:,columns]>0).all(1)
        print(chrom,group,'valid tiles',valid.sum(),len(valid),flush=True)
        for width in WIDTHS:
            if group=='gst_only' and width!=200: continue
            size=width//100
            x=x0.reshape(len(d),100//size,size,len(MOTIFS)).sum(2)
            sig=obs[:,:,columns].reshape(len(d),100//size,size,columns.sum()).mean(2,dtype='f8')
            div=means[:,columns][:,None,:]
            normalized=np.divide(sig,div,out=np.zeros_like(sig),where=div>0)
            np.testing.assert_allclose(normalized[valid].mean(1),1,atol=1e-7)
            measures={'ratio':normalized}
            if group=='all_assays' and width==200:measures['log']=np.log2(sig+.25)
            for score,y in measures.items():
                for subset,m in [('all',np.ones(x.shape[:2],bool)),('zero_CG',x[:,:,-1]==0)]:
                    if subset=='zero_CG' and width>200:continue
                    for sel in SELECTORS:
                        if (group=='gst_only' or score=='log') and sel!='emseq_CAother':continue
                        for direction in [-1,1]:
                            use=valid&d[sel].eq(direction).to_numpy()
                            xx,xy,nt,ns=moments(x[use],y[use],m[use])
                            name=f'{group}_{width}_{score}_{subset}_{sel}_{direction}'
                            arrays[name+'_xx']=xx
                            arrays[name+'_xy']=xy
                            records.append(dict(chr=chrom,tracks=group,width=width,score=score,subset=subset,
                                              selector=sel,direction=direction,n_candidate=d[sel].eq(direction).sum(),
                                              n_tile=nt,n_segment=ns,key=name))
    pd.DataFrame(records).to_csv(DEST/f'{chrom}.tsv',sep='\t',index=False)
    np.savez_compressed(DEST/f'{chrom}.npz',**arrays)
    print('Done',chrom,len(records),flush=True)

def launch(chrom):
    subprocess.run([sys.executable,__file__,'--child',chrom],check=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--child',choices=AUT)
    p.add_argument('--workers',type=int,default=2)
    args=p.parse_args()
    DEST.mkdir(exist_ok=True)
    if args.child:run(args.child)
    else:
        selected_tiles().to_parquet(DEST/'chosen.parquet',index=False)
        track_table().to_csv(OUT/'intratile_tracks.tsv',sep='\t',index=False)
        with ThreadPoolExecutor(args.workers) as pool:list(pool.map(launch,AUT))
        for chrom in AUT:
            for ext in ['npz','tsv']:
                f=DEST/f'{chrom}.{ext}'
                target=OUT/'intratile_moments'
                target.mkdir(exist_ok=True)
                (target/f.name).write_bytes(f.read_bytes())
