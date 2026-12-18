# investigations/asymmetry/effects.py
"""Compute right minus left contrasts and split-sample checks without orienting elements by any outcome."""
from extract import AUTO, BANDS, STORE, TAB, TRACK, CG, qc_samples, read, write, pd, np, pa, hash_file
from argparse import ArgumentParser
import gc

DEST=STORE/'effects'
SPLIT_A=dict(atac=[1,2,3], ac=[1,2,3], ub=[1,3,4], me3=[1,2],
             k36me2=[1,2], k36me3=[1,2,3], ring=[1])
MAIN=['atac','ac','ub']
MARKS=['atac','ac','ub','me3','k36me2','k36me3','z','zac','zub','ring']
MOD=['mc','hmc','sum']
SAMPLES=qc_samples()
IDENTITY=['chrom','reference','center','id','band']
PARAMS=['gc','nref','ncg','ns']
CHIP=TRACK[TRACK.stage.eq('adult')&TRACK.mark.isin(MARKS)].copy()
# Replicate IDs of H2A.Zac have different flowcell order in the two genotypes.
# This split uses the verified BAM-to-track key. Leave entire sequencing runs out.
VARIANT=TAB.parents[1]/'variant/results'
def split_table():
    match=read(VARIANT/'bam_matches.tsv')
    z=read(VARIANT/'bam_metadata.tsv')
    best=match.loc[match['rank']==1]
    assert set(best.chrom)=={'chr10','chr19'} and len(best)==2*len(z)
    assert best.nominal.eq(best.track).all() and z.track.is_unique
    assert set(z.track)==set(CHIP.loc[CHIP.mark.isin(['z','zac','zub']),'track'])
    lanes=z.set_index('track').flowcell_lane.to_dict()
    groups=[]
    for r in CHIP.itertuples():
        if r.track in lanes:
            seq=int(lanes[r.track].split(':')[1])
            assert seq in ([190,239,330] if r.mark=='z' else [354,375])
            use_A=seq in [190,239,354]
        else:use_A=r.replicate in SPLIT_A[r.mark]
        groups.append('A' if use_A else 'B')
    return groups
CHIP['split']=split_table()
EARLY=TRACK[TRACK.stage.eq('P12')&TRACK.mark.isin(['ac','ub','me3'])]
ALLCOL=IDENTITY+['side']+PARAMS+CG+CHIP.track.tolist()+EARLY.track.tolist()

def dna_contrasts(l,r,out):
    for k in MOD:
        vals={}
        for arm,df in [('L',l),('R',r)]:
            v=df[CG].to_numpy(float).reshape(len(df),len(SAMPLES),2)
            vals[arm]=v.sum(axis=2) if k=='sum' else v[:,:,MOD.index(k)]
        y=vals['R']-vals['L']
        z=(vals['R']+vals['L'])/2
        for age,label in [('adult',''),('P12','e_')]:
            sub=SAMPLES[SAMPLES.stage.eq(age)].copy()
            key=['sex','batch'] if age=='adult' else ['sex','pseudo']
            if age=='P12':
                # A stable ordering of biological samples within sex only. No assumed mouse pairing.
                sub['pseudo']=sub.sample_id.str[-1].astype(int)
            ctrl=sub[sub.condition.eq('control')].sort_values(key)
            mut=sub[sub.condition.eq('mutant')].sort_values(key)
            assert ctrl[key].reset_index(drop=True).equals(mut[key].reset_index(drop=True))
            dy=y[:,mut.index]-y[:,ctrl.index]
            name=label+k
            out[name]=dy.mean(axis=1)
            out[name+'_ctrl']=y[:,ctrl.index].mean(axis=1)
            out[name+'_ctrlmean']=z[:,ctrl.index].mean(axis=1)
            out[name+'_broad']=(z[:,mut.index]-z[:,ctrl.index]).mean(axis=1)
            for j,idx in enumerate(sub.index):
                out[f'{name}_y{j}']=y[:,idx]
            if age=='adult':
                assert ctrl.batch.tolist()==[1,2,1,2]
                for j,s in enumerate(['A','B']):
                    out[name+'_'+s]=dy[:,j::2].mean(axis=1)
                    out[name+'_'+s+'ctrl']=y[:,ctrl.index[j::2]].mean(axis=1)
                    out[name+'_'+s+'ctrlmean']=z[:,ctrl.index[j::2]].mean(axis=1)
    assert np.allclose(out['sum'],out['mc']+out['hmc'])

def track_effects(l,r,out):
    for age,df in [('adult',CHIP),('P12',EARLY)]:
        for mark,q in df.groupby('mark'):
            prefix=mark if age=='adult' else 'e_'+mark
            v={a:d[q.track].to_numpy(dtype=float) for a,d in [('L',l),('R',r)]}
            for x in v.values():
                assert x.min()>-1.e-5
                np.maximum(x,0.,out=x)
            splits=['full','A','B'] if age=='adult' else ['full']
            for sub in splits:
                incl=np.ones(len(q),bool) if sub=='full' else q.split.eq(sub).to_numpy()
                g=q.condition.eq('mut').to_numpy()
                i=incl&~g
                j=incl&g
                assert i.sum()==j.sum() and i.sum()>0
                name=prefix if sub=='full' else prefix+'_'+sub
                # Effect on log2 mean relative signal. Use the same interval and library identities on both arms.
                raw=np.column_stack([v[a][:,ix].mean(axis=1) for a in ['L','R'] for ix in [i,j]])
                lc,lm,rc,rm=np.log2(raw+.25).T
                out[name]=(rm-rc)-(lm-lc)
                out[name+'ctrl' if sub!='full' else name+'_ctrl']=rc-lc
                out[name+'ctrlmean' if sub!='full' else name+'_ctrlmean']=(rc+lc)/2
                if sub=='full':
                    out[name+'_broad']=((rm-rc)+(lm-lc))/2
                    out[name+'_min']=np.minimum(raw[:,0]+raw[:,1], raw[:,2]+raw[:,3])/2
                if mark in MAIN and age=='adult':
                    u,w,t,f=raw.T
                    # A large pseudocount or a common scale across all four measurements tests low-signal behavior.
                    out[name+'_linear']=((f-t)-(w-u))/(.25+raw.mean(axis=1))
                    out[name+'_pc1']=np.log2((f+1)*(u+1)/((t+1)*(w+1)))

def summarize(chrom):
    x=pd.read_parquet(STORE/(chrom+'.parquet'),columns=ALLCOL,use_threads=False)
    l=x.loc[x.side.eq('L')].reset_index(drop=True)
    r=x.loc[x.side.eq('R')].reset_index(drop=True)
    assert l[IDENTITY].equals(r[IDENTITY]) and l.chrom.eq(chrom).all()
    del x
    eligible=(l.ncg>=3)&(r.ncg>=3)&(l.ns+r.ns==0)
    l=l.loc[eligible].reset_index(drop=True)
    r=r.loc[eligible].reset_index(drop=True)
    tmp={p+'_'+s:d[p].to_numpy() for p in PARAMS[:-1] for s,d in [('L',l),('R',r)]}
    dna_contrasts(l,r,tmp)
    track_effects(l,r,tmp)
    num=pd.DataFrame(tmp,dtype='float32')
    assert np.isfinite(num.to_numpy()).all()
    summary=pd.concat([l[IDENTITY],num],axis=1)
    f=DEST/(chrom+'.parquet')
    summary.to_parquet(f,index=False,compression='zstd')
    print(chrom,len(summary),num.shape[1],f.stat().st_size,flush=True)
    return dict(chrom=chrom,rows=len(summary),size=f.stat().st_size,sha256=hash_file(f))

def load(ref,band,cols=None):
    f=[DEST/(c+'.parquet') for c in AUTO]
    cols=None if cols is None else list(dict.fromkeys(IDENTITY+list(cols)))
    df=pd.read_parquet(f,columns=cols,filters=[('reference','=',ref),('band','=',band)],use_threads=False)
    n=read(TAB/'support.tsv')
    n=n.loc[n.reference.eq(ref)&n.band.eq(band),'eligible'].item()
    assert len(df)==n and df.id.is_unique and df.chrom.nunique()==19
    return df

if __name__=='__main__':
    DEST.mkdir(parents=True,exist_ok=True)
    write(CHIP[['track','mark','condition','replicate','split']],TAB/'splits.tsv')
    write(SAMPLES[['sample_id','stage','condition','batch','sex']].assign(column=[f'y{j%8}' for j in range(16)]),
          TAB/'dna_order.tsv')
    docs=[]
    for c in AUTO:
        docs.append(summarize(c))
        gc.collect()
    d=pd.DataFrame(docs)
    assert d.rows.sum()==read(TAB/'support.tsv').eligible.sum()
    write(d,TAB/'contrasts_manifest.tsv')
    for ref in ['lineage','atac','ub']:
        for b in range(len(BANDS)):
            data=load(ref,b,['mc','hmc','sum'])
            assert np.allclose(data['sum'],data.mc+data.hmc,atol=.00001)
