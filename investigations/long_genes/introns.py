# investigations/long_genes/introns.py
"""Stranded adult nuclear read-pair counts along GENCODE vM10 genes on mm10."""
import os,shlex,subprocess,argparse
import numpy as np
import pandas as pd
from pathlib import Path
import bioframe as bf
import pysam
from common import AUTO,LENGTHS,COLUMNS,blacklists,read,write,W,L,hash_file
from regions import clean

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
RNA=HERE.parent/'rna/tables'
MOUSE=Path(os.environ.get('RNA_MOUSE',L/'rnaseq/mouse'))
TEMP=W/'scratch/long_genes'
STORE=W/'retained/long_genes'
SAF=STORE/'intron.saf'
ACCESS='gene_id_unversioned'
MIN_LENGTH=30000
EDGE=100


def annotation():
    # Global masks preserve only introns unique to one annotated gene on either strand.
    g=read(RNA/'gencode_vM10_genes_bed_coordinates.tsv')
    assert g.gene_id.is_unique and g[ACCESS].is_unique and g.strand.isin(['+','-']).all()
    g=g.loc[g.chrom.isin(AUTO)].reset_index(drop=True)
    z=bf.overlap(g[COLUMNS],g[COLUMNS],how='inner',return_index=True,return_overlap=True)
    overlap=z[z['index']<z['index_']]
    mask=pd.DataFrame(dict(chrom=overlap.chrom,start=overlap.overlap_start,end=overlap.overlap_end))
    path=MOUSE/'gencode.vM10.annotation.gtf'
    h=read(RNA/'core_input_checksums.tsv')
    assert hash_file(path)==h.loc[h.input=='gencode_annotation','sha256'].item()
    exons=set()
    with path.open('rt') as f:
        for line in f:
            if line.startswith('#'):continue
            fields=line.split('\t',6)
            c=fields[0]
            if c not in AUTO or fields[2]!='exon':continue
            exons.add((c,max(0,int(fields[3])-1-EDGE),min(int(fields[4])+EDGE,LENGTHS[c])))
    exon=pd.DataFrame(sorted(exons),columns=COLUMNS)
    blacklist=list(blacklists().values())
    total=bf.merge(pd.concat([mask,exon,*blacklist],ignore_index=True),min_dist=0)
    print('excluded regions',len(mask),'gene intersections',len(exon),'unique buffered exons',len(total),'merged intervals',flush=True)
    x=g[((g.end-g.start)>=MIN_LENGTH)&g.biotype.eq('protein_coding')].copy()
    x=clean(x)
    x=x[~x.cre].reset_index(drop=True)
    length=x.end-x.start
    # Deciles are genomic, oriented so that decile 0 is always nearest to the TSS.
    cuts=[]
    for i in range(10):
        d=np.where(x.strand=='+',i,9-i)
        cuts.append(x[['chrom','strand',ACCESS]].assign(start=x.start+length*d//10,end=x.start+length*(d+1)//10,decile=i))
    parts=pd.concat(cuts,ignore_index=True).rename(columns={ACCESS:'gid'})
    pieces=bf.subtract(parts,total[COLUMNS])
    for key in ['start','end','decile']:pieces[key]=pieces[key].astype('int64')
    pieces=pieces.sort_values(COLUMNS).reset_index(drop=True)
    assert ((pieces.end-pieces.start)>0).all()
    prev=pieces.groupby('chrom').end.shift()
    assert (prev.isna()|(pieces.start>=prev)).all()
    assert len(bf.overlap(pieces,total[COLUMNS],how='inner'))==0
    covered=bf.overlap(pieces[COLUMNS],g[COLUMNS+[ACCESS]],how='inner',return_index=True)
    assert len(covered)==len(pieces)
    assert (pieces.gid.to_numpy()[covered['index'].to_numpy(int)]==covered[ACCESS+'_'].to_numpy()).all()
    pieces['GeneID']=pieces.gid+'_'+pieces.decile.astype(str)
    info=pieces.assign(bp=pieces.end-pieces.start).groupby(['GeneID','gid','decile'],as_index=False).agg(length=('bp','sum'),pieces=('bp','size'))
    saf=pieces[['GeneID',*COLUMNS,'strand']].copy()
    saf['start']+=1
    saf.columns=['GeneID','Chr','Start','End','Strand']
    write(saf,SAF)
    write(saf,TAB/'intron.saf.gz')
    write(info,TAB/'intron_regions.tsv.gz')
    print('coding genes ≥30 kb outside Cre',len(x),'with unique sequence',info.gid.nunique(),'regions',len(info),
          'bases',info.length.sum(),'SAF checksum',hash_file(SAF),flush=True)

def bam_list():
    d=read(RNA/'public_rnaseq_biology.tsv')
    d=d[d.stage.eq('adult')].sort_values(['condition','public_name']).reset_index(drop=True)
    assert d.condition.value_counts().to_dict()=={'mut':7,'ctrl':7}
    d['bam']=d.public_name.map(lambda s:str(MOUSE/'aligned'/f'{s}_Aligned.sortedByCoord.out.bam'))
    return d


def count(strand,threads):
    prefix=os.getenv('CLEAVE_PREFIX','/home/ubuntu/miniconda3/envs/cleave')
    m=bam_list()
    sources=[]
    for i,q in m.iterrows():
        f=Path(q.bam)
        with pysam.AlignmentFile(f,'rb') as bam:
            assert bam.has_index() and all(bam.get_reference_length(c)==LENGTHS[c] for c in AUTO)
            sources.append(dict(sample=q.public_name,accession=q.accession,source=q.bam,mapped=bam.mapped,
                                size=f.stat().st_size,mtime_ns=f.stat().st_mtime_ns))
    write(pd.DataFrame(sources),TAB/'intron_bam.tsv')
    out=STORE/f'intron_{strand}.tsv'
    nstrand={'sense':2,'opposite':1}[strand]
    cmd=[os.getenv('CONDA_EXE','/home/ubuntu/miniconda3/bin/conda'),'run','--prefix',prefix,'--no-capture-output',
         'featureCounts','-p','--countReadPairs','-B','-Q','30','-s',str(nstrand),'--nonSplitOnly',
         '--fracOverlap','1','-F','SAF','-a',str(SAF),'--tmpDir',str(TEMP),'-T',str(threads),'-o',str(out),*m.bam]
    print('saf',hash_file(SAF),'command',shlex.join(cmd),flush=True)
    subprocess.run(cmd,cwd=TEMP,check=True)
    names=dict(zip(m.bam,m.public_name))
    c=read(out,comment='#')
    qc=read(str(out)+'.summary')
    assert list(c.columns[6:])==m.bam.tolist()==list(qc.columns[1:])
    c=c.rename(columns=names)
    qc=qc.rename(columns=names)
    assert (c[m.public_name]>=0).all().all()
    assert np.array_equal(c[m.public_name].sum().values,qc.loc[qc.Status.eq('Assigned'),m.public_name].values[0])
    meta=read(TAB/'intron_regions.tsv.gz')
    assert len(c)==len(meta)
    check=meta.merge(c[['Geneid','Length']+list(m.public_name)],left_on='GeneID',right_on='Geneid',validate='one_to_one')
    assert len(check)==len(c) and (check.length==check.Length).all()
    write(check.drop(columns=['Geneid','Length']),TAB/f'intron_{strand}.tsv.gz')
    write(qc,TAB/f'intron_{strand}_qc.tsv')
    print(qc.to_string(index=False),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('task',choices=['build','sense','opposite'])
    p.add_argument('--threads',type=int,default=2)
    args=p.parse_args()
    if args.task=='build':annotation()
    else:count(args.task,args.threads)
