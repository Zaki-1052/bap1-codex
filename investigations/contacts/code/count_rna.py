# investigations/contacts/code/count_rna.py
"""Count adult nuclear RNA fragments directly at 25 kb bins on mm10."""
from common import *
from age_rna import RDIR
from raw_maps import chromsizes
import pysam, subprocess

BAMDIR=Path(os.getenv('RNA_BAM_DIR',str(LAB/'rnaseq/mouse/aligned')))
LIBS=[f'RNAseqLate{g}{i}' for g in ['Ctrl','Mut'] for i in range(1,8)]
SCRATCH=Path(os.environ['TMPDIR'])
def main():
    info()
    fn=RDIR/'adult_workbook_te_library_matches.tsv'
    labels=pd.read_csv(fn,sep='\t')
    assert set(labels.te_sample)==set(LIBS)
    assert labels.mutual_best.all()
    bams=[BAMDIR/f'{s}_Aligned.sortedByCoord.out.bam' for s in LIBS]
    sizes=chromsizes()
    for path in bams:
        with pysam.AlignmentFile(path,'rb') as bam:
            assert all(bam.get_reference_length(c)==n for c,n in sizes.items())
            print(path.name,bam.mapped,'aligned records')
    saf=SCRATCH/'autosomes.saf'
    windows=[]
    for c,n in sizes.items():
        for a in range(0,n,25000):
            windows.append((f'{c}_{a}',c,a+1,min(a+25000,n),'+'))
    annotation=pd.DataFrame(windows,columns=['GeneID','Chr','Start','End','Strand'])
    annotation.to_csv(saf,index=False,sep='\t')
    result=CACHE/'rna_bins.counts.txt'
    params=['conda','run','--prefix',os.getenv('CLEAVE_PREFIX','/home/ubuntu/miniconda3/envs/cleave'),'--no-capture-output',
        'featureCounts','-p','--countReadPairs','-B','-Q','30','--largestOverlap','-F','SAF','-a',str(saf),'-s','0',
        '--tmpDir',str(SCRATCH),'-T','4','-o',str(result),*map(str,bams)]
    print(' '.join(params))
    subprocess.run(params,check=True,cwd=SCRATCH)
    frame=pd.read_csv(result,sep='\t',comment='#')
    assert len(frame)==len(annotation)
    assert np.array_equal(frame.Geneid,annotation.GeneID)
    assert np.array_equal(frame.Start,annotation.Start) and np.array_equal(frame.End,annotation.End)
    assert list(frame.columns[6:])==list(map(str,bams))
    frame=frame.rename(columns={**dict(zip(map(str,bams),LIBS,strict=True)),'Chr':'chrom','Start':'start','End':'end'})
    frame['start']-=1
    stats=pd.read_csv(str(result)+'.summary',sep='\t').rename(columns=dict(zip(map(str,bams),LIBS,strict=True)))
    print(stats.to_string(index=False))
    assert np.array_equal(frame[LIBS].sum().to_numpy(),stats.loc[stats.Status=='Assigned',LIBS].values[0])
    tsv(stats,'rna_bin_qc.tsv')
    tsv(frame[['chrom','start','end',*LIBS]],'rna_bin_counts.tsv.gz')
    file_index([fn,*bams],'rna_bin_sources.tsv')
if __name__=='__main__': main()
