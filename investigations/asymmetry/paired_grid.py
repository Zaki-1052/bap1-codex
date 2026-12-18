# investigations/asymmetry/paired_grid.py
"""Aggregate disjoint adjacent arms on a genome-fixed grid. No window depends on chromatin or DNA values."""
from effects import *
from common import OUT,W,R,COLUMNS,LENGTHS,FA,blacklists,overlaps,cg_grid
from measure import get_signal,binned_average
import pysam
GR=STORE/'fixed'
GR.mkdir(exist_ok=True)
WIDTH=[1,2,4,8,16,25,50,100,200,400]
RNA=R/'investigations/contacts/results'
RNASAMPLES=[f'RNAseqLate{gt}{j}' for gt in ['Ctrl','Mut'] for j in range(1,8)]
PCSAM=[f'{gt}_M{i}' for gt in ['ctrl','mut'] for i in range(1,4)]
TRACKS=CHIP.track.tolist()+EARLY.track.tolist()

def larger_arms(chrom,n,src):
    # Each new RNA value is the mean coverage per 25 kb in the library.
    r=read(RNA/'rna_bin_counts.tsv.gz') if src is None else src[0]
    libs=read(RNA/'rna_bin_libraries.tsv') if src is None else src[1]
    p=read(OUT/'adult_pc1.tsv.gz') if src is None else src[2]
    assert libs['sample'].tolist()==RNASAMPLES
    r=r[r.chrom==chrom].sort_values('start').iloc[:n].reset_index(drop=True)
    assert np.array_equal(r.start,25000*np.arange(n))
    assert ((r.end-r.start)==25000).all()
    r=r.merge(p[[*COLUMNS,*PCSAM]],on=COLUMNS,how='left',validate='one_to_one')
    return r[RNASAMPLES].to_numpy(float)*1.e6/libs.effective.to_numpy()[None,:],r[PCSAM].to_numpy(float)

def covariates(start,unit,rna,pc,out):
    def reduce(a):
        return a[:len(start)*2*unit].reshape(len(start),2,unit,-1).mean(axis=2)
    for k,x,group0 in [('rna',np.log2(.10+reduce(rna)),[0,1,3,5]),('pc',reduce(pc),[0,1])]:
        if k=='rna':assert np.isfinite(x).all()
        n=x.shape[-1]//2
        for label,indices in [('',np.arange(n)),('_A',np.array(group0)),('_B',np.setdiff1d(np.arange(n),group0))]:
            ctrl=x[:,:,indices].mean(axis=2)
            mut=x[:,:,indices+n].mean(axis=2)
            out[k+label]=np.diff(mut-ctrl,axis=1)[:,0]
            base=k+label+('ctrl' if label else '_ctrl')
            out[base]=np.diff(ctrl,axis=1)[:,0]
            out[base+'mean']=ctrl.mean(axis=1)
            if not label:out[k+'_broad']=(mut-ctrl).mean(axis=1)
    out['pc_complete']=np.isfinite(out['pc'])

def share(l,r,out):
    mat=[]
    for frame in [l,r]:
        rates=frame[CG].to_numpy(float).reshape(len(l),16,2)[:,8:,:]
        tot=rates.sum(axis=2)
        # The fraction of modified CpGs called 5hmC is undefined if a library lacks a modified call.
        # Avoid interpreting small or absent denominators. Preserve a separate support flag.
        v=np.divide(rates[:,:,1]*100,tot,where=tot>0,out=np.full_like(tot,np.nan))
        mat.append((v,tot))
    dy=mat[1][0]-mat[0][0]
    out['share_ok']=np.minimum(mat[0][1],mat[1][1]).min(axis=1)>=5
    for key,g in [('',[0,1,2,3]),('_A',[0,2]),('_B',[1,3])]:
        g=np.array(g)
        out['share'+key]=np.where(out['share_ok'],(dy[:,g+4]-dy[:,g]).mean(axis=1),np.nan)
    out['share_ctrl']=np.where(out['share_ok'],dy[:,:4].mean(axis=1),np.nan)

def genome(c,resources):
    src=W/'retained/regions/tiles'/(c+'.parquet')
    n=LENGTHS[c]//1000
    raw=pd.read_parquet(src,columns=COLUMNS+['nref','ncg']+CG+TRACKS,use_threads=False).iloc[:n].copy()
    starts=np.arange(n)*1000
    assert np.array_equal(raw.start,starts) and np.array_equal(raw.end,starts+1000)
    assert raw.chrom.eq(c).all()
    bad=pd.concat(blacklists().values())
    bad=bad[bad.chrom==c]
    with pysam.FastaFile(str(FA)) as a:
        sequence=np.frombuffer(a.fetch(c,0,n*1000).upper().encode(),dtype='u1').reshape(n,-1)
    hits=(sequence==78).any(axis=1)|overlaps(starts,starts+1000,bad.start,bad.end)
    gc=((sequence==67)|(sequence==71)).mean(axis=1)
    del sequence
    rna,pc=larger_arms(c,n//25,resources)
    sig=raw[TRACKS].to_numpy(float)
    assert np.isfinite(sig).all()
    calls=raw.ncg.to_numpy()
    dna=raw[CG].to_numpy(float)
    assert np.isnan(dna[calls==0]).all() and np.isfinite(dna[calls>0]).all()
    dna[calls==0]=0
    # Return means over dyads, never means over 1 kb bins with unequal numbers of sites.
    dna*=calls[:,None]
    counts=np.column_stack([raw.nref,calls])
    dyad,v=cg_grid(c)
    sampled=[]
    pieces=[]
    rng=np.random.default_rng(4033+int(c[3:]))
    check_signal=get_signal(c,'adult_ub_ctrl_all_1')
    for w in WIDTH:
        k=n//(2*w)
        size=k*2*w
        def pool(x):return x[:size].reshape(2*k,w,-1)
        arm_ct=pool(counts).sum(axis=1)
        arm_ok=~pool(hits).any(axis=(1,2))
        clean=arm_ok.reshape(k,2).all(1)
        elig=clean&(arm_ct[:,1].reshape(k,2).min(axis=1)>=3)
        assert elig.sum()>=2, (c,w,k,clean.sum(),elig.sum())
        take=np.repeat(elig,2)
        core=arm_ct[take]
        rawstart=starts[0:size:2*w]
        a=starts[:size:w][take]
        y=100*pool(dna).sum(axis=1)[take]/core[:,1,None]
        z=pool(sig).mean(axis=1)[take]
        arms=pd.concat([pd.DataFrame(dict(gc=pool(gc).mean(axis=1)[take,0],nref=core[:,0],ncg=core[:,1])),
                        pd.DataFrame(y,columns=CG),pd.DataFrame(z,columns=TRACKS)],axis=1)
        ix=rng.choice(len(a),size=4,replace=False)
        chk=binned_average(check_signal,a[ix],a[ix]+w*1000)
        np.testing.assert_allclose(chk,arms.adult_ub_ctrl_all_1.to_numpy()[ix],atol=1.e-5,rtol=1.e-5)
        for i in ix:
            first,last=dyad.searchsorted([a[i],a[i]+w*1000])
            assert core[i,1]==last-first
            np.testing.assert_allclose(y[i],v[first:last].mean(axis=0,dtype=float).ravel()*100,atol=.0001)
        l=arms.iloc[0::2];r=arms.iloc[1::2]
        vals={p+'_'+s:d[p].to_numpy() for p in PARAMS[:-1] for s,d in [('L',l),('R',r)]}
        dna_contrasts(l,r,vals)
        track_effects(l,r,vals)
        share(l,r,vals)
        if w>=25:
            assert w%25==0
            broad={}
            covariates(rawstart,w//25,rna,pc,broad)
            vals.update({name:x[elig] for name,x in broad.items()})
        frame=pd.DataFrame(vals,dtype='float32')
        frame['arm_kb']=w
        frame['chrom']=c
        frame['start']=rawstart[elig]
        frame['end']=frame['start']+w*2000
        assert np.array_equal(frame.start,a[::2]) and np.array_equal(frame.end,a[1::2]+1000*w)
        ncomplete=int(frame.pc_complete.sum()) if w>=25 else 0
        sampled.append(dict(chrom=c,arm_kb=w,total=k,clean=clean.sum(),eligible=elig.sum(),
                            share_ok=int(frame.share_ok.sum()),pc_complete=ncomplete))
        pieces.append(frame)
    path=GR/(c+'.parquet')
    panel=pd.concat(pieces,ignore_index=True)
    panel.to_parquet(path,compression='zstd',index=False)
    print(c,len(panel),path.stat().st_size,flush=True)
    return sampled,dict(chrom=c,path=str(path),size=path.stat().st_size,sha256=hash_file(path))

def frames(w,cols=None):
    d=pd.read_parquet([GR/(c+'.parquet') for c in AUTO],columns=cols,filters=[('arm_kb','=',w)],use_threads=False)
    n=read(TAB/'grid_n.tsv')
    assert len(d)==n.loc[n.arm_kb.eq(w),'eligible'].sum()
    assert d.chrom.nunique()==19
    return d

if __name__=='__main__':
    args=ArgumentParser()
    args.add_argument('--pilot',action='store_true')
    a=args.parse_args()
    res=read(RNA/'rna_bin_counts.tsv.gz'),read(RNA/'rna_bin_libraries.tsv'),read(OUT/'adult_pc1.tsv.gz')
    assert SAMPLES.batch.to_list()[8:]==[1,2,1,2,1,2,1,2]
    ns=[];checks=[]
    for c in (["chr19"] if a.pilot else AUTO):
        rows,check=genome(c,res)
        ns.extend(rows);checks.append(check)
        gc.collect()
    q=pd.DataFrame(ns)
    print(q.groupby('arm_kb').sum(numeric_only=True).to_string())
    if not a.pilot:
        write(q,TAB/'grid_n.tsv')
        write(pd.DataFrame(checks),TAB/'grid_sources.tsv')

