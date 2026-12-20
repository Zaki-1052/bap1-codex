# synthesis/code/refresh.py
"""The lab replaced the Fig. 2E spatial null while the Phase 2 report was being written."""
import gzip
import os
import hashlib
from pathlib import Path
import sys
from datetime import datetime,timezone

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, false_discovery_control, t
import bioframe as bf

SRC=Path(__file__).resolve().parents[1]
ROOT=SRC.parent
PRIOR=ROOT/'reviews/synthesis_contacts'
CACHE=PRIOR/'data/lab'
HERE=SRC/'hic'
LAB=Path(os.environ.get('LAB_2','/data2/rs_256'))
PAPER=LAB/'hic/cool/paper'
F1=PAPER/'Figure1_domain_remodeling/scripts/panelC_overlap'
F2=PAPER/'Figure2_active_cis_loops'
S=F2/'scripts/panelE_overlap'
RUN=LAB/'workdir/overlap/runs/261220_loops_2E'
DIRS={'marks.csv':F2/'results/panelE_overlap/HM_in_loops_labelshuffle_combined_results.csv',
      'F2E.csv':F2/'results/F2E_overlap_enrichment.csv',
      'generator.py.txt':F2/'scripts/stage_fig2_data.py',
      'run.R.txt':S/'run_261220_HM_labelshuffle.R',
      'engine.R.txt':S/'label_shuffle.R',
      'F1_engine.R.txt':F1/'label_shuffle.R',
      'live_engine.R.txt':LAB/'workdir/overlap/label_shuffle.R',
      **{k+'.bed.gz':RUN/'beds'/('loops_'+k+'.bed') for k in ['up','down','invariant']}}
COLS=['chrom','start','end']
CHROM=[f'chr{i}' for i in range(1,20)]
MARKS=['K27ac','K27me3','K119ub','ATAC']


def collect():
    out=[]
    for key,path in DIRS.items():
        raw=path.read_bytes()
        file=HERE/key
        buf=gzip.compress(raw,mtime=0) if key.endswith('.gz') else raw
        if file.exists():
            if buf!=file.read_bytes():
                raise ValueError(('Previous snapshot exists. Use a new copy.',path))
        else:
            file.write_bytes(buf)
        out.append([key,path,len(raw),hashlib.sha256(raw).hexdigest(),
                   datetime.fromtimestamp(path.stat().st_mtime,timezone.utc).isoformat()])
    pd.DataFrame(out,columns=['file','source','size','sha256','mtime']).to_csv(HERE/'sources.tsv',sep='\t',index=False)
    print('Sources',len(out),flush=True)


def bed(p):
    b=pd.read_csv(p,sep='\t',usecols=range(3),header=None,names=COLS)
    return b[b.chrom.isin(CHROM)].reset_index(drop=True)


def flag(q,target):
    # Count one hit per region even if several anchors touch the same region.
    return bf.count_overlaps(q[COLS],target[COLS],return_input=False)['count'].to_numpy()>0


def compare(obs,ref):
    left=obs[COLS].sort_values(COLS).reset_index(drop=True)
    right=ref[COLS].sort_values(COLS).reset_index(drop=True)
    pd.testing.assert_frame_equal(left,right,check_dtype=False)


def measures(n,a,N,K):
    exp=n*K/N
    b=n-a
    c=K-a
    d=N-n-K+a
    assert min(n,a,N,K,b,c,d)>0
    return np.log2(a/exp),np.log2((a+.5)*(d+.5)/(b+.5)/(c+.5))


def audit():
    hashes=pd.read_csv(HERE/'sources.tsv',sep='\t')
    for row in hashes.itertuples():
        p=HERE/row.file
        buf=p.read_bytes()
        if row.file.endswith('.gz'):
            buf=gzip.decompress(buf)
        assert len(buf)==row.size and hashlib.sha256(buf).hexdigest()==row.sha256
    assert hashes[hashes.file.str.endswith('engine.R.txt')].sha256.nunique()==1
    mask=bed(CACHE/'perm_mask.bed.gz')
    loops=pd.read_csv(CACHE/'F2_classified.tsv.gz',sep='\t',low_memory=False)
    assert len(loops)==38055
    targets={}
    for k,direction in [('up','up_in_mutant'),('down','down_in_mutant'),('invariant','non_significant')]:
        a=loops[loops.direction.eq(direction)]
        ends=pd.concat([a[[f'chr{i}',f'start{i}',f'end{i}']].set_axis(COLS,axis=1) for i in [1,2]])
        united=bf.merge(ends[ends.chrom.isin(CHROM)],min_dist=0)
        recorded=bed(HERE/f'{k}.bed.gz')
        compare(united,recorded)
        targets['loops_'+k]=recorded[~flag(recorded,mask)].reset_index(drop=True)
    full=pd.read_parquet(ROOT/'paper/fullpeaks/inputs.parquet').query("stage=='adult'")
    summ=pd.read_csv(HERE/'marks.csv')
    assert len(summ)==24
    stage=pd.read_csv(HERE/'F2E.csv')
    old=pd.read_csv(CACHE/'F2E.csv')
    assert len(stage)==len(old)==42
    same=(~stage['query'].str.startswith(tuple(MARKS)))
    assert same.sum()==18
    pd.testing.assert_frame_equal(stage[same].reset_index(drop=True),old[same].reset_index(drop=True))
    observations=[]
    for mark in MARKS:
        a=pd.read_table(CACHE/f'adult_{mark}_fields.tsv.gz').rename(columns={'seqnames':'chrom'})
        a['start']-=1
        f=full[full.assay.eq(mark)].copy()
        compare(f,a[['chrom','Peak_Start','Peak_End']].assign(Peak_Start=a.Peak_Start-1).set_axis(COLS,axis=1))
        for label in ['annotation','full']:
            b=a if label=='annotation' else f
            z=b[~flag(b,mask)].reset_index(drop=True)
            for sign,key in [(1,'up'),(-1,'down')]:
                qname=mark+'_'+key
                query=z.label.eq(sign).to_numpy()
                for target,chrom in targets.items():
                    inside=flag(z,chrom)
                    expected_row=summ[(summ.QuerySet==qname)&(summ.TargetSet==target)]
                    current=stage[(stage['query']==qname)&(stage.target==target)]
                    assert len(expected_row)==len(current)==1
                    r,s=expected_row.iloc[0],current.iloc[0]
                    n,hits,N,K=int(query.sum()),int(sum(query&inside)),len(z),int(inside.sum())
                    fe,odds=measures(n,hits,N,K)
                    if label=='annotation':
                        np.testing.assert_array_equal([n,hits,N,K],[r.n_query,r.observed,r.n_universe,r.n_target_in_universe])
                        np.testing.assert_array_equal([n,hits],[s.n_query,s.observed])
                        np.testing.assert_allclose([fe,odds],[r.log2FE,r.log2OR],rtol=0,atol=.00005001)
                        np.testing.assert_allclose([s.log2OE,s.log2OR,s.padj],[r.log2FE,r.log2OR,r.padj])
                        assert s.engine=='label-shuffle'
                    p=min(1.,2*min(hypergeom.cdf(hits,N,K,n),hypergeom.sf(hits-1,N,K,n)))
                    jk=[]
                    for c in CHROM:
                        ok=z.chrom.to_numpy()!=c
                        jk.append(measures(sum(query&ok),sum(query&inside&ok),int(ok.sum()),sum(inside&ok))[1])
                    h=t.ppf(.975,18)*np.sqrt(18)*np.std(jk)
                    observations.append([mark,qname,target,label,n,hits,N-n,K-hits,fe,odds,odds-h,odds+h,
                                         p,r.padj,r.log2OR])
    a=pd.DataFrame(observations,columns=['mark','query','target','geometry','query_n','query_hits','other_n','other_hits',
        'log2_OE','log2_OR','chr_lo','chr_hi','p_doubled_exact','lab_q_annotation','lab_log2_OR'])
    a['q_six']=a.groupby(['geometry','mark']).p_doubled_exact.transform(lambda v:false_discovery_control(v.to_numpy()))
    a['q_24']=a.groupby('geometry').p_doubled_exact.transform(lambda v:false_discovery_control(v.to_numpy()))
    a['sign_changed']=np.sign(a.log2_OR)!=np.sign(a.lab_log2_OR)
    a['within_mark_call_changed']=a.q_six.lt(.05)!=a.lab_q_annotation.lt(.05)
    a['magnitude_difference']=a.log2_OR-a.lab_log2_OR
    print(a.groupby('geometry')[['sign_changed','within_mark_call_changed']].sum().to_string())
    print(a.query("geometry=='full'")[['query','target','query_n','query_hits','other_n','other_hits','log2_OR',
        'chr_lo','chr_hi','lab_log2_OR','lab_q_annotation','q_six','q_24']].round(4).to_string(index=False))
    print('max change',a.magnitude_difference.abs().max())
    if 'capture' in sys.argv:
        a.to_csv(HERE/'compare.tsv',sep='\t',index=False)
    else:
        pd.testing.assert_frame_equal(a,pd.read_table(HERE/'compare.tsv'),rtol=1e-10,atol=1e-14)
    print('24 mark comparisons reconstructed, 18 other cells agree with earlier staging.')


if __name__=='__main__':
    if 'capture' in sys.argv:collect()
    audit()
