# investigations/gene_contacts/code/rna.py
"""Recount 5 kb tiles of nuclear RNA with the laboratory alignments and the earlier counting rules."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
import subprocess
import shlex
import hashlib
from inputs import ROOT,WORK,CONT,TEMP,AUTOS,TARGET,save,read

PREFIX=os.environ.get('CLEAVE_PREFIX','/home/ubuntu/miniconda3/envs/cleave')
BAM=Path(os.environ.get('RNA_BAM_DIR','/data2/rs_256/rnaseq/mouse/aligned'))
SAMPLES=[f'RNAseqLate{g}{i}' for g in ('Ctrl','Mut') for i in range(1,8)]


def main():
    sizes=Path(os.environ['REPOS'])/'mariner_hi-c/peaks/mm10.chrom.sizes'
    lengths=pd.read_csv(sizes,sep='\t',header=None,index_col=0)[1].loc[AUTOS]
    old=read(CONT/'results/rna_bin_sources.tsv')
    meta=read(CONT/'results/rna_bin_libraries.tsv')
    assert meta['sample'].tolist()==SAMPLES
    base=read(TARGET/'grid.parquet')[['chrom','start','gene']]
    parts=[]
    for chrom,n in lengths.items():
        x=np.arange(0,n,5000)
        parts.append(pd.DataFrame(dict(Chr=chrom,Start=x+1,End=np.minimum(n,x+5000),Strand='+')))
    q=pd.concat(parts,ignore_index=True)
    assert len(q)==492558
    q.insert(0,'GeneID',q.Chr+'_'+(q.Start-1).astype(str))
    saf=TEMP/'rna.saf'
    q.to_csv(saf,sep='\t',index=False)
    bams=[str(BAM/(name+'_Aligned.sortedByCoord.out.bam')) for name in SAMPLES]
    cmd=['conda','run','--prefix',PREFIX,'--no-capture-output','featureCounts']
    subprocess.run(cmd+['-v'],check=True,cwd=TEMP)
    y=TEMP/'rna5.tsv'
    args=cmd+['-p','--countReadPairs','-B','-Q','30','--largestOverlap','-F','SAF','-a',str(saf),'-s','0',
              '--tmpDir',str(TEMP),'-T','6','-o',str(y),*bams]
    print(shlex.join(args),flush=True)
    subprocess.run(args,check=True,cwd=TEMP)
    data=pd.read_csv(y,sep='\t',comment='#')
    assert data.shape==(len(q),20) and data.columns[6:].tolist()==bams
    for name in ['Chr','Start','End','Strand','Geneid']:
        assert np.array_equal(data[name],q['GeneID' if name=='Geneid' else name])
    names=dict(zip(bams,SAMPLES,strict=True))
    totals=pd.read_csv(str(y)+'.summary',sep='\t').rename(columns=names)
    assert np.array_equal(data[bams].sum(axis=0),totals.loc[totals.Status=='Assigned',SAMPLES].values[0])
    save(totals,'rna_counts_qc.tsv')
    data=data.rename(columns={**names,'Chr':'chrom','Start':'start'})
    data['start']-=1
    check=data.groupby(['chrom',data.start//25000])[SAMPLES].sum()
    prior=read(CONT/'results/rna_bin_counts.tsv.gz')
    prior=prior.set_index(['chrom',prior.start//25000])[SAMPLES].sort_index()
    assert check.index.equals(prior.index)
    report=[]
    for k,p in zip(SAMPLES,bams,strict=True):
        a=check[k]
        b=prior[k]
        r=np.corrcoef(np.log1p(a),np.log1p(b))[0,1]
        assert r>.95
        print(k,'agreement after rebinning',r,a.sum()-b.sum(),flush=True)
        report.append([k,p,r,int(a.sum()),int(b.sum())])
    result=base.merge(data[['chrom','start',*SAMPLES]],on=['chrom','start'],how='left',validate='one_to_one')
    assert result[SAMPLES].notna().all(axis=None)
    assert base.equals(result[base.columns])
    for p,record in zip(bams,report,strict=True):
        path=Path(p)
        with path.open('rb') as f:
            h=hashlib.file_digest(f,'sha256').hexdigest()
        assert old.loc[old.path.str.endswith('/'+path.name),'sha256'].tolist()==[h]
        record.extend([path.stat().st_size,h])
        print('verified',path.name,flush=True)
    save(pd.DataFrame(report,columns=['sample','bam','log1p_r','assigned_5kb','assigned_25kb','bytes','sha256']),
         'rna_bams.tsv')
    save(result,'rna_5kb.parquet')
    print('complete',len(result),result[SAMPLES].eq(0).all(axis=1).sum(),'zero throughout')


if __name__=='__main__':
    main()
