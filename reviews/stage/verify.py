# reviews/stage/verify.py
"""Independent re-read of four DMR beds and the 32 fraction tracks for the age result."""
import os
from pathlib import Path
import gzip
import re
from contextlib import ExitStack
import numpy as np
import pandas as pd
import pyBigWig

HERE=Path(__file__).resolve().parent
ROOT=Path(os.environ['RESEARCH'])
REPOS=Path(os.environ['REPOS'])
WORK=Path(os.environ['WORK'])
TAB=ROOT/'investigations/progression/results'
ZHAO=WORK/'downloads/nuclear/GSE339012_H3K27ac_IVEd14_ctrl.bigwig'


def dmr():
    key=['Chromosome','Start','End','Name']
    sets={}
    for age,p in [('P12',REPOS/'early-modality/Results'),
                  ('adult',REPOS/'mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results')]:
        for feature in ['mc','hmc']:
            path,=(p/'gencode.vM25.mouse.genes.annotation').glob('DMR_*/DMR_'+feature+'_control__mutant_*.bed')
            d=pd.read_table(path,dtype={'Chromosome':str}).set_index(key)
            assert d.index.is_unique
            label=age+'_'+feature
            sets[label+'_effect']=d.mean_mod_group_2-d.mean_mod_group_1
            sets[label+'_hit']=d.dmr_qvalue.lt(.05)
    q=pd.concat(sets,axis=1,join='inner').reset_index()
    assert len(q)==20971
    q['early']=q.P12_mc_hit&q.P12_hmc_hit
    q['adult']=q.adult_mc_hit&q.adult_hmc_hit
    q['upH']=q.early&q.P12_mc_effect.lt(0)&q.P12_hmc_effect.gt(0)
    q['switch']=q.upH&q.adult&q.adult_mc_effect.gt(0)&q.adult_hmc_effect.lt(0)
    q['persist']=q.upH&q.adult&q.adult_mc_effect.lt(0)&q.adult_hmc_effect.gt(0)
    assert (q.early&q.adult).sum()==1019 and q['switch'].sum()==278 and q.persist.sum()==509
    q=q[q.upH].copy()
    q['chrom']='chr'+q.Chromosome
    # Check symbol and both original genomic endpoints against the source GTF.
    rows=[]
    with gzip.open(REPOS/'mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz','rt') as handle:
        for line in handle:
            if line.startswith('#'):continue
            f=line.split('\t')
            if f[2]!='gene' or not re.fullmatch('chr(?:[1-9]|1[0-9])',f[0]):continue
            attrs=dict(re.findall(r'(\w+) "([^"]+)"',f[8]))
            if attrs['gene_type']!='protein_coding':continue
            rows.append((attrs['gene_id'],attrs['gene_name'],f[0],int(f[3])-1,int(f[4])-1))
    g=pd.DataFrame(rows,columns=['id','Name','chrom','Start','End'])
    q=q.merge(g,on=['Name','chrom','Start','End'],validate='one_to_one')
    for f in ['tads/cre_artifact_blacklist.bed','abc/reference/mm10_merged_blacklist.bed']:
        mask=pd.read_table(REPOS/'mariner_hi-c'/f,header=None,usecols=[0,1,2])
        valid=np.ones(len(q),bool)
        for c,regions in mask.groupby(0):
            idx=np.flatnonzero(q.chrom.eq(c))
            for i in idx:
                valid[i]=not ((regions[1]<q.End.iat[i]+1)&(regions[2]>q.Start.iat[i])).any()
        q=q[valid].reset_index(drop=True)
    print('P12 dual calls in M− H+ direction with clean matching genes',len(q),flush=True)
    with pyBigWig.open(str(ZHAO)) as bw:
        q['P20']=[bw.stats(t.chrom,t.Start,t.End+1,type='mean',exact=True)[0] for t in q.itertuples()]
    assert q.P20.notna().all()
    return q


def verify():
    d=dmr()
    clean=pd.read_table(TAB/'switch_genes.tsv.gz').query('early_class')
    assert set(clean.id)<=set(d.id)
    kept=d.loc[d.id.isin(clean.id)].sort_values('P20').reset_index(drop=True)
    assert len(kept)==1221 and kept.P20.is_unique
    np.testing.assert_allclose(np.log2(kept.P20+.01),clean.set_index('id').loc[kept.id,'d14'],atol=1.e-6)
    kept['group']=1+np.maximum(0,np.ceil(np.arange(len(kept))/244)-1).astype(int)
    assert kept.groupby('group').size().to_list()==[245,244,244,244,244]
    z=kept.groupby('group').agg(n=('id','size'),switch=('switch','sum'),persist=('persist','sum'),minimum=('P20','min'),maximum=('P20','max'))
    print(z.to_string(),flush=True)
    assert z.loc[1,'switch']==0 and z.loc[5,'switch']==125
    z.to_csv(HERE/'quintiles.tsv',sep='\t')
    meta=pd.read_table(ROOT/'manifests/evoc_samples.tsv')
    samples=meta.sort_values(['stage','sample_id']).reset_index(drop=True)
    chosen=pd.concat([g.sample(8,random_state=331+j) for j,g in kept.groupby('group')])
    rows=[]
    with ExitStack() as stack:
        sources={(i,k):stack.enter_context(pyBigWig.open(str(REPOS/r[k]))) for i,r in samples.iterrows() for k in ['mc','hmc']}
        for t in chosen.itertuples():
            data=[]
            for key,handle in sources.items():
                chunks=handle.intervals(t.chrom,t.Start,t.End+1)
                assert chunks and all(b-a==1 for a,b,_ in chunks)
                data.append(pd.Series({a:rate for a,b,rate in chunks},name=key))
            x=pd.concat(data,axis=1,join='inner')
            item=clean.set_index('id').loc[t.id]
            assert len(x)==item.ncg
            for age in ['P12','adult']:
                for mark in ['mc','hmc']:
                    s=x.xs(mark,axis=1,level=1).mean(axis=0)
                    y=s[samples.stage.eq(age)].groupby(samples.condition).mean()
                    direct=100*(y.mutant-y.control)
                    ref=item[age+'_'+mark+'_common']
                    assert abs(direct-ref)<2.e-5,(direct,ref)
                    rows.append(dict(id=t.id,name=t.Name,group=t.group,age=age,mark=mark,n=len(x),direct=direct,stored=ref))
    y=pd.DataFrame(rows)
    y.to_csv(HERE/'cpg_check.tsv',sep='\t',index=False)
    print('verified',len(y),'largest error in percentage points',abs(y.direct-y.stored).max())

if __name__=='__main__':verify()
