# reviews/synthesis_contacts/code/short_loops.py
"""Compare HiCCUPS-nominated pixels and all opportunities on the same short-range reference."""
import argparse
import gzip
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from anchors import MAP, AUTO, SAMPLE, OUT, R, W, STEP, weights, hash_file
from pair_model import Diagonals
from contrasts import test
from versions import PAPER

SCALE=STEP//5000
LO,HI=4,40
OLD=OUT/'data/lab'
CURRENT=PAPER/'reference/loops'
PAIR=['chrom','left','right']
GROUPS=['both_PC','both_PC_both_CTCF','both_PC_other_CTCF','both_Enh','both_CTCF_other','all']


def preserve_sources():
    maps=[]
    for f,n in [(CURRENT/'edger_3x3_loops_P13_annotated.tsv','P13_classified.tsv.gz'),
        (PAPER/'Figure2_active_cis_loops/scripts/edger3x3/11_annotate.R','F2_classes.source.R.txt'),
        (PAPER/'Figure3_polycomb_cis_range/scripts/upstream/fig3C_shared_anchor.py','F3_pairing.source.py.txt')]:
        src=f.read_bytes()
        blob=gzip.compress(src,mtime=0) if n.endswith('.gz') else src
        new=OLD/n
        if new.exists(): assert new.read_bytes()==blob
        new.write_bytes(blob)
        maps.append(dict(path=str(f),sha256=hash_file(f),copy=n))
    pd.DataFrame(maps).to_csv(OUT/'checks/loop_sources.tsv',sep='\t',index=False)


def candidate_windows(grid):
    # Record original candidates and projections separately, including unsuitable pairs.
    xx=[]; support=[]; overlap=[]
    for stage,name in [('adult','F2_classified.tsv.gz'),('P13','P13_classified.tsv.gz')]:
        d=pd.read_table(OLD/name)
        d['chrom']=d.chr1
        assert d.chr1.eq(d.chr2).all() and (d.start2>d.start1).all()
        assert d.loop_id.is_unique
        for j,key in [('1','left'),('2','right')]:
            d[key]=(d['start'+j]+d['end'+j])//(2*STEP)
            idx=pd.MultiIndex.from_arrays([d.chrom,d[key]*STEP])
            info=grid.set_index(['chrom','start']).loc[idx,['valid','hub','ordinary','hub_ring','top10']]
            for col in info: d[key+'_'+col]=info[col].to_numpy()
        d['eligible_bases']=d.left_valid & d.right_valid
        d['separation']=d.right-d.left
        d['short']=d.separation.between(LO,HI-1)
        d['both_PC']=(d.anchor1_type=='Polycomb')&(d.anchor2_type=='Polycomb')
        ctcf=d.anchor1_CTCF&d.anchor2_CTCF
        d['both_PC_both_CTCF']=d.both_PC&ctcf
        d['both_PC_other_CTCF']=d.both_PC&~ctcf
        d['both_Enh']=(d.anchor1_type=='Active_Enhancer')&(d.anchor2_type=='Active_Enhancer')
        d['both_CTCF_other']=~d.both_PC&ctcf
        d['all']=True
        if stage=='adult': assert d.both_PC.sum()==497
        for label,f in [('all',d.both_PC),('gain',d.both_PC&(d.direction=='up_in_mutant')),
                        ('loss',d.both_PC&(d.direction=='down_in_mutant'))]:
            z=d[f]
            for key in ['hub','ordinary','top10','hub_ring']:
                n=z['left_'+key].astype(int)+z['right_'+key].astype(int)
                overlap.append(dict(stage=stage,subset=label,feature=key,all=len(z),valid=int(z.eligible_bases.sum()),
                         short=int((z.eligible_bases&z.short).sum()),one_or_both=int(((n>0)&z.eligible_bases).sum()),
                         both=int((n==2).sum()),both_short=int(((n==2)&z.short).sum())))
        for label in GROUPS:
            q=d[d[label]]
            z=q[q.eligible_bases&q.short]
            p=z.drop_duplicates(PAIR)
            xx.append(p[PAIR].assign(panel=label,selection=stage))
            support.append(dict(selection=stage,panel=label,candidates=len(q),
                      short=int(q.short.sum()),valid_short=len(z),unique=len(p),chromosomes=p.chrom.nunique()))
        d[d.both_PC].to_csv(OUT/f'data/{stage}_pc_loops.tsv.gz',sep='\t',index=False,
                          compression={'method':'gzip','mtime':0})
    cross=pd.DataFrame(overlap)
    print(cross.to_string(index=False),flush=True)
    cross.to_csv(OUT/'results/loop_membership.tsv',sep='\t',index=False)
    sup=pd.DataFrame(support)
    print(sup.to_string(index=False),flush=True)
    sup.to_csv(OUT/'results/loop_support.tsv',sep='\t',index=False)
    pairs=pd.concat(xx,ignore_index=True)
    pairs.to_csv(OUT/'data/short_candidates.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    return pairs


def extract(grid,pairs,name):
    # Each 25 kb pixel is exactly the sum of its 25 source 5 kb pixels.
    rows=[]
    measures=pd.read_table(OUT/f'data/{name}_blocks.tsv.gz').query('band=="short"').set_index(['scheme','chr_a','panel'])
    with h5py.File(MAP/(name+'.cool'),'r') as f:
        w=weights(f,grid)
    offsets=np.arange(LO,HI)
    i,j=np.indices((5,5))
    delta=offsets[:,None]*SCALE+(j-i).ravel()[None,:]
    for c in AUTO:
        z=grid[grid.chrom==c]
        ww=w[z.index]
        n=len(z)
        assert np.array_equal(z.start.values,np.arange(n)*STEP)
        good=z.valid.to_numpy()
        raw=np.load(W/'retained/contacts/maps'/f'{name}_{c}.npy',mmap_mode='r')
        assert raw.shape[1]>delta.max()
        mat=np.zeros((n,HI-LO),dtype=np.float64)
        # Triangular representation. Last partial bin cannot enter the common mask.
        valid=np.zeros_like(mat,dtype=bool)
        for idx,d in enumerate(offsets):
            valid[:-d,idx]=good[:-d]&good[d:]
        ii,kk=np.where(valid); jj=ii+offsets[kk]
        assert np.all(jj<n)
        first=ii[:,None]*SCALE+i.ravel()[None,:]
        mat[ii,kk]=raw[first,delta[kk]].sum(axis=1)
        observed=mat[ii,kk]
        diag=Diagonals(n)
        sub=pairs[pairs.chrom==c]
        for scheme in ['raw','balanced']:
            counts=observed if scheme=='raw' else observed*ww[ii]*ww[jj]
            mat[ii,kk]=counts
            tot=mat.sum(axis=0)
            marg=mat.sum(axis=1)+np.bincount(jj,weights=counts,minlength=n)
            n_by_gap=valid.sum(axis=0)
            assert n_by_gap.min()>0
            t=np.zeros(n)
            t[offsets]=tot
            fit,coef,log=diag.fit(t,marg)
            # Reproduce each aggregate from a different counting path.
            for k in ['hub','ordinary','hub_joint','ac_top']:
                label=z[k].to_numpy()
                use=label[ii]&label[jj]
                old=measures.loc[(scheme,c,k)]
                np.testing.assert_allclose(counts[use].sum(),old.observed,rtol=1.e-8)
                np.testing.assert_allclose((tot/n_by_gap)[kk[use]].sum(),old.uniform,rtol=1.e-8,atol=1.e-8)
                expect=(fit[ii[use]]*fit[jj[use]])*coef[offsets[kk[use]]]
                np.testing.assert_allclose(expect.sum(),old.conditional,rtol=1.e-8,atol=1.e-8)
            for (stage,class_name),q in sub.groupby(['selection','panel']):
                left,right=q.left.to_numpy(),q.right.to_numpy()
                off=right-left
                assert np.all(valid[left,off-LO])
                obs=mat[left,off-LO].sum()
                u=(tot/n_by_gap)[off-LO].sum()
                e=(fit[left]*fit[right]*coef[off]).sum()
                rows.append(dict(sample=name,selection=stage,panel=class_name,scheme=scheme,chrom=c,
                              n_pairs=len(left),observed=obs,uniform=u,conditional=e))
        del raw
    print('Verified 4 complete short-band aggregations and measured candidate windows for',name,flush=True)
    return pd.DataFrame(rows)


def statistics(frame):
    items=[]; samples=[]
    key=['selection','panel','scheme','sample']
    for chrom in ['none']+AUTO:
        table=frame[frame.chrom!=chrom].groupby(key,as_index=False)[['n_pairs','observed','uniform','conditional']].sum()
        assert (table[['observed','uniform','conditional']]>0).all().all()
        table['enrichment']=np.log2(table.observed/table.uniform)
        table['margins']=np.log2(table.conditional/table.uniform)
        table['preference']=np.log2(table.observed/table.conditional)
        if chrom=='none':
            table.to_csv(OUT/'results/loops_by_library.tsv',sep='\t',index=False)
        mm=table.melt(id_vars=key,value_vars=['enrichment','margins','preference'],var_name='metric')
        mm=mm.pivot(index=['selection','panel','scheme','metric'],columns='sample',values='value')[SAMPLE]
        for comparison in test(mm.to_numpy()):
            items.append(pd.concat([mm.index.to_frame(index=False),comparison],axis=1).assign(omit=chrom))
    z=pd.concat(items)
    by=['selection','panel','scheme','metric','comparison']
    q=z[z.omit=='none'].copy().drop(columns=['omit'])
    extremum=z[z.omit!='none'].groupby(by).delta_log2.agg(['min','max']).rename(columns={'min':'omit_chr_min','max':'omit_chr_max'})
    q=q.merge(extremum,on=by,validate='1:1')
    q.to_csv(OUT/'results/short_loops.tsv',sep='\t',index=False,na_rep='NA')
    print(q.query('comparison=="adult" and scheme=="balanced"').round(4).to_string(index=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--snapshot',action='store_true')
    args=parser.parse_args()
    if args.snapshot: preserve_sources()
    grid=pd.read_table(OUT/'data/grid.tsv.gz')
    candidates=candidate_windows(grid)
    blocks=pd.concat([extract(grid,candidates,s) for s in SAMPLE],ignore_index=True)
    blocks.to_csv(OUT/'data/loop_blocks.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    statistics(blocks)
