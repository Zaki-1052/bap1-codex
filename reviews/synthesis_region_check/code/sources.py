# reviews/synthesis_region_check/code/sources.py
"""Validate regional data against external component files, without importing analysis code."""
from pathlib import Path
from contextlib import ExitStack
from itertools import product
import re
import numpy as np
import pandas as pd
import pysam
import pyBigWig

from shared import W, I, N, C, D, REPOS, LAB, KEY, FULL, ALL, panel, donors, table, digest, emit

RETAINED=W/'retained'
PILOT=RETAINED/'contacts/pilot25.parquet'
FA=W/'reference_data/mm10.fa'
SOURCE=[]
TESTS=[]

def record(file,scope,sha=None):
    path=Path(file)
    measured=digest(path) if sha is not False else None
    if sha:
        assert measured==sha, path
    SOURCE.append(dict(path=str(path),bytes=path.stat().st_size,sha256=measured,scope=scope))

def compare(x,y,field,tol=1e-9):
    a=np.asarray(x)
    b=np.asarray(y)
    assert a.shape==b.shape
    np.testing.assert_allclose(a,b,atol=tol,rtol=0,equal_nan=True,err_msg=field)
    TESTS.append(dict(field=field,n=a.size,missing=np.isnan(a).sum(),
                      max_abs_difference=np.nanmax(abs(a-b)),threshold=tol))

def pilot_data(x):
    record(PILOT,'all rows')
    p=pd.read_parquet(PILOT,use_threads=False)
    x=x.merge(p,on=KEY,how='left',validate='1:1')
    reduced=x[KEY].copy()
    _,link=donors()
    donors_per_group={g:sorted(s.pilot.dropna()) for g,s in link.groupby('condition_donor')}
    assert donors_per_group=={'ctrl':['ctrl_3139','ctrl_3200'],'mut':['mut_3201','mut_3391']}
    for chemistry,ctx in product(['emseq','wgbs'],['CAC','CC']):
        stem=f'{chemistry}_{ctx}'
        cols=[f'{stem}_delta_{a}-{b}' for a,b in product(*donors_per_group.values())]
        compare(x[cols].to_numpy().mean(axis=1),x[stem],stem)
        reduced[stem+'_without3139']=x[[c for c in cols if '3139' not in c]].mean(axis=1,skipna=False)
    return reduced

def pc(x):
    for age in ['P13','adult']:
        path=LAB/f'hic/Homer_ref/{age}_compartments.txt'
        versions=table(C/'development_files.tsv')
        row=versions[versions.path.str.endswith(path.name)]
        assert len(row)==1
        record(path,'all regional bins',row.sha256.item())
        hdr=pd.read_csv(path,sep='\t',nrows=0).columns.to_list()
        labels={g:[s for s in hdr if re.search('/'+g+r'_M[123]/',s) and 'PeakID' not in s] for g in ['ctrl','mut']}
        assert [len(v) for v in labels.values()]==[3,3]
        p=pd.read_csv(path,sep='\t',usecols=['seqnames','start','end']+labels['ctrl']+labels['mut'])
        p=x[FULL].merge(p.rename(columns={'seqnames':'chrom'}),on=FULL,how='left',validate='1:1')
        means={g:p[cols].mean(axis=1,skipna=False) for g,cols in labels.items()}
        compare(means['mut']-means['ctrl'],x[age+'_change'],age+' ΔPC1')
        compare((means['mut']+means['ctrl'])/2,x[age+'_meanpc'],age+' average PC1')

def cgs(d,chrom,tile):
    samples=table(I/'acquisition/results/libraries.tsv').sort_values('offset')
    grid=RETAINED/f'cg/{chrom}.npz'
    record(grid,'common positions',tile.grid)
    with np.load(grid) as g:
        assert g['sample_id'].tolist()==samples.sample_id.tolist()
        pos=g['pos']
        shared=(g['rates']>=0).all(axis=(1,2))
    assert np.all(pos[1:]>pos[:-1])
    values=[]
    with pysam.FastaFile(str(FA)) as fa:
        ref=np.frombuffer(fa.fetch(chrom).upper().encode('ascii'),dtype='S1')
    assert (ref[pos]==b'C').all() and (ref[pos+1]==b'G').all()
    del ref
    for stage,sha in [('P12',tile.p12),('adult',tile.adult)]:
        f=RETAINED/f'quant/{stage}/{chrom}.npz'
        record(f,'integer calls',sha)
        with np.load(f) as h:
            assert h['sample_id'].tolist()==samples.loc[samples.stage==stage,'sample_id'].tolist()
            assert h['fields'].tolist()==['num_mC','num_hmC','num_modC','num_C','num_total']
            dat=h['raw']
        assert dat.shape==(len(pos),8,5)
        shared&=(dat[:,:,2:4].sum(2)>0).all(1)
        values.append(dat)
    assert shared.sum()==tile.dyads
    pp=pos[shared]
    left=pp.searchsorted(d.start)
    right=pp.searchsorted(d.end)
    compare(right-left,d.exact_n,chrom+' common count',0)
    order=[]
    expect=[]
    for j,counts in enumerate(values):
        ongrid=counts[shared]
        assert np.min(ongrid[:,:,:4])>=0
        assert (ongrid[:,:,0]+ongrid[:,:,1]<=ongrid[:,:,2]).all()
        for k in range(8):
            a=ongrid[:,k,:3].astype(np.float64)
            a/=ongrid[:,k,2:4].sum(1)[:,None]
            # Sum without using the original analysis' bin-identifier weighting.
            sums=np.vstack((np.zeros(3),np.cumsum(a,axis=0)))
            expect.append((sums[right]-sums[left])/(right-left)[:,None]*100)
            order.extend(f'{s}{8*j+k}' for s in 'MHT')
    compare(np.hstack(expect),d[order],chrom+' library M,H,T',2e-8)
    print(chrom,'bins',len(d),'sample means',len(d)*len(order),'peak error',TESTS[-1]['max_abs_difference'])

def contexts(chrom,start,fa):
    seq=fa.fetch(chrom,start-2,start+25002).upper()
    assert len(seq)==25004
    plus=[m.start()-2 for m in re.finditer('(?=CAC)',seq)]
    minus=[m.start() for m in re.finditer('(?=GTG)',seq)]
    candidates=np.array(plus+minus,dtype=int)
    return np.sort(candidates[(candidates>=0)&(candidates<25000)])

def direct_cac(x):
    # Select regular locations independently of response, requiring all pilot CAC pairs.
    q=x.loc[x.valid&x.wgbs_CAC.notna()&x.emseq_CAC.notna()].sort_values(KEY)
    sources=table(N/'pilot_inputs.tsv')
    samples=table(I/'cohorts/results/deep_EM_evoC.tsv').pilot.dropna().tolist()
    assert len(samples)==4
    files={}
    for label in ['ctrl','mut']:
        files[label]=REPOS/f'new/noncg-combined/nonCG_{label}.bw'
    for v in sources.itertuples():
        method,sample=v.track.split('_',1)
        assert sample in samples
        f=REPOS/f'sdsc/noncg_bigwigs/bigwigs/{method}/{sample}.nonCG.bw'
        assert f.stat().st_size==v.size
        files[v.track]=f
    assert len(files)==10
    for f in files.values():
        record(f,'targeted CAC reread',False)
    record(FA,'CG orientation and targeted CAC context',False)
    assert Path(str(FA)+'.fai').exists()
    data=[]
    with ExitStack() as ctx:
        bw={n:ctx.enter_context(pyBigWig.open(str(f))) for n,f in files.items()}
        fa=ctx.enter_context(pysam.FastaFile(str(FA)))
        for chrom,d in q.groupby('chrom'):
            for row in d.iloc[np.linspace(0,len(d)-1,5).astype(int)].itertuples():
                idx=contexts(chrom,row.start,fa)
                # Pilot WGBS has a documented R-tree problem after chr9. The source
                # package used UCSC on those chromosomes. Do not silently read empty data.
                vals={n:h.values(chrom,row.start,row.end,numpy=True)[idx].astype(float)
                      for n,h in bw.items() if not(n.startswith('wgbs') and int(chrom[3:])>=10)}
                result=dict(chrom=chrom,start=row.start,end=row.end,n_CAC_reference=len(idx))
                for assay in ['deep','emseq','wgbs']:
                    if assay=='wgbs' and 'wgbs_ctrl_3200' not in vals:
                        continue
                    groups=[('ctrl','mut')] if assay=='deep' else list(product(
                        [a for a in vals if a.startswith(assay+'_ctrl')],[b for b in vals if b.startswith(assay+'_mut')]))
                    assert len(groups)==(1 if assay=='deep' else 4)
                    partial=[]
                    for ctrl,mut in groups:
                        delta=vals[mut]-vals[ctrl]
                        assert np.isfinite(delta).any()
                        if assay=='deep':
                            assert np.isfinite(delta).sum()==row.all_CAC_n
                            result['deep_n']=row.all_CAC_n
                        partial.append(np.nanmean(delta)*100)
                    result[assay]=np.mean(partial)
                    result[assay+'_reference']=getattr(row,'all_CAC_diff' if assay=='deep' else assay+'_CAC')
                data.append(result)
    tab=pd.DataFrame(data)
    for label in ['emseq','wgbs','deep']:
        compare(tab[label],tab[label+'_reference'],label+' CAC directly from tracks',1e-5)
    return tab

def main():
    x=panel()
    pc(x)
    red=pilot_data(x)
    per_bin=direct_cac(x)
    print('direct CAC',TESTS[-3:])
    regions=table(I/'acquisition/results/tiles.tsv').set_index('chrom')
    for chrom in ALL:
        cgs(x[x.chrom==chrom],chrom,regions.loc[chrom])
    emit(red,'pilot_omission.parquet')
    emit(per_bin,'cac_recount.tsv')
    emit(pd.DataFrame(TESTS),'external_checks.tsv')
    emit(pd.DataFrame(SOURCE),'source_files.tsv')

if __name__=='__main__':
    main()
