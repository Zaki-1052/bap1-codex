# investigations/specificity/prepare.py
"""Predefine the local comparison set and measure sequence, pre-existing context and independent signals."""
from common import *
from measure import fetch,tracks,pc_at
from scipy.stats import rankdata
import pysam
from itertools import product

HOME=Path(__file__).resolve().parent
TAB=HOME/"results"
STORAGE=W/'retained/specificity'
for f in (TAB,STORAGE):f.mkdir(exist_ok=True,parents=True)
AUX=W/'retained/spatial'
TA=tracks().query("role=='primary'").reset_index(drop=True)
ALPH='ACGT'
WORDS=[''.join(x) for x in product(ALPH,repeat=2)]
LOOK=np.full(256,4,dtype='u1')
LOOK[list(map(ord,ALPH))]=np.arange(4)
RESTRICT=R/'investigations/composition/results'
MARKS=['ub','ac','me3','k36me2','k36me3','ring','z','zac','zub','gst']
META=qc_samples()

def indexed(chrom,seq,positions,s,e):
    """Neighboring base composition on the reference strand at assayed CpGs."""
    left,right=np.searchsorted(positions,s),np.searchsorted(positions,e)
    counts=right-left
    J=np.repeat(left-np.r_[0,np.cumsum(counts)[:-1]],counts)+np.arange(counts.sum())
    p=positions[J]
    assert np.all(seq[p]==1)&np.all(seq[p+1]==2)
    u,v=seq[p-1],seq[p+2]
    k=np.where((u<=3)&(v<=3),4*u+v,16)
    rows=np.repeat(np.arange(len(s)),counts)
    tally=np.bincount(rows*17+k,minlength=17*len(s)).reshape(-1,17)
    return tally

def seq_stats(x):
    stats=[]
    with pysam.FastaFile(str(FA)) as db:
        for chrom,z in x.groupby('chrom',sort=False):
            with np.load(C/f'{chrom}.npz') as b:
                ps=b['pos']
                pos=ps[(b['rates']>=0).all(axis=(1,2))]
            text=db.fetch(chrom).upper()
            seq=LOOK[np.frombuffer(text.encode(),dtype="u1")]
            GC=np.cumsum(np.r_[False,(seq==1)|(seq==2)],dtype="i4")
            c=z.center.to_numpy()
            a,b=c-200,c+201
            e,d=c-2000,c-500
            h,g=c+501,c+2001
            core=indexed(chrom,seq,pos,a,b)
            flank=indexed(chrom,seq,pos,e,d)+indexed(chrom,seq,pos,h,g)
            assert np.array_equal(core.sum(1),z.n_core) and np.array_equal(flank.sum(1),z.n_flank)
            rec=pd.DataFrame(dict(i=z.index,
                gc_core=(GC[b]-GC[a])/401,gc_flank=(GC[d]-GC[e]+GC[g]-GC[h])/3000))
            for zone,pairs,locs in [('core',core,[(a,b)]),('flank',flank,[(e,d),(h,g)])]:
                nr=sum(np.searchsorted(ps,b0)-np.searchsorted(ps,a0) for a0,b0 in locs)
                n=pairs.sum(axis=1)
                rec['coverage_'+zone]=n/nr
                rec['cpg_'+zone]=np.log(nr)
                rec['sites_'+zone]=np.log(n)
                # Exclude the final context from regression if there is no ambiguous adjacent base.
                for k,name in enumerate(WORDS+['NX']):rec[f'kmer_{zone}_{name}']=pairs[:,k]/n
            row=len(z)//2
            center=int(c[row])
            v=text[center-200:center+201]
            assert abs((v.count('G')+v.count('C'))/401-rec.gc_core.iloc[row])<1.e-10
            assert abs(np.log(text[center-200:center+202].count("CG"))-rec.cpg_core.iloc[row])<1.e-7
            stats.append(rec)
    out=pd.concat(stats).sort_values('i').set_index('i')
    assert np.array_equal(out.index,x.index) and np.isfinite(out.values).all()
    return out

def describe_features():
    base=pd.read_parquet(AUX/'atac.parquet')
    x=base[base.selected].copy()
    seq=seq_stats(x)
    x=pd.concat([x,seq],axis=1)
    x['log_distance']=np.log1p(x.tss_dist)
    data={}
    for mark in ['atac',*MARKS]:
        for age in ['adult','P12']:
            use=TA.loc[TA.mark.eq(mark)&TA.stage.eq(age)]
            if not len(use):continue
            data[mark,age]=use
    for win,tag in [('core','core'),('local','local')]:
        q=fetch('atac',win,columns=['row','center','width',*TA.track])
        assert np.array_equal(q.row,base.row) and np.array_equal(q.center,base.center)
        q=q.loc[x.index]
        if win=='core':x['log_width']=np.log(q.width)
        features={}
        for (mark,age),meta in data.items():
            title=f'{age}_{tag}_{mark}'
            ctrl=meta.loc[meta.condition.eq("ctrl"),'track']
            mut=meta.loc[meta.condition.eq("mut"),'track']
            u=np.log2(q[ctrl].mean(axis=1)+.25)
            v=np.log2(q[mut].mean(axis=1)+.25)
            features[title+"_control"]=u.values
            features[title+"_effect"]=(v-u).values
            for side,k in [('ctrl',ctrl),('mut',mut)]:
                # Track-level ranks provide an alternative summary insensitive to a common scale factor.
                features[title+"_"+side+"_rank"]=q[k].rank(axis=0,pct=True).mean(axis=1).to_numpy()
        x=pd.concat([x,pd.DataFrame(features,index=x.index)],axis=1)
    for age in ['P13','adult']:
        q=pc_at(x,age)
        print("PC1",age,q.columns.to_list()[:16],len(q),flush=True)
        # Preserve unmeasured coordinates explicitly for secondary PC1 matching.
        cols=[c for c in q if c not in COLUMNS]
        for label in ['ctrl','mut']:
            selected=[c for c in cols if c.startswith(label+'_M')]
            assert len(selected)==3
            x[age+'_PC_'+label]=q[selected].mean(axis=1,skipna=False).to_numpy()
    with np.load(AUX/'atac.npz') as z:
        assert np.array_equal(z['row'],base.row.values)
        p=z['pp'][x.index][:,[0,2]].astype(float)
    assert p.shape==(len(x),2,16,2) and np.isfinite(p).all()
    meth={}
    for i,zone in enumerate(['core','flank']):
        for j,name in enumerate(['m','h']):
            meth[f'young_{zone}_{name}']=p[:,i,:4,j].mean(axis=1)
            meth[f'young_dx_{zone}_{name}']=p[:,i,4:8,j].mean(axis=1)-p[:,i,:4,j].mean(axis=1)
            for k in [1,2]:
                meth[f'control{k}_{zone}_{name}']=p[:,i,[7+k,9+k],j].mean(axis=1)
    x=pd.concat([x,pd.DataFrame(meth,index=x.index)],axis=1)
    x['panel_index']=x.index
    assert x.index.is_unique and not x.duplicated(['chrom','center']).any()
    print("Support",x.groupby('direction').size().to_dict(),flush=True)
    print(x[['gc_core','gc_flank','cpg_core','cpg_flank','coverage_core','coverage_flank','log_width']].describe().to_string(),flush=True)
    x.to_parquet(STORAGE/'features.parquet',index=False,compression='zstd')
    np.savez_compressed(STORAGE/'dna.npz',row=x.row.to_numpy(),value=p.astype('f4'))

if __name__=="__main__":describe_features()
