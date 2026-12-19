# investigations/cerebellar_dnmt/raw_map.py
"""Check the restricted alignment implementation on artificial reads, then use the public mates."""
import gzip
import json
import subprocess
import pysam
from study import *
from common import FA

EXE=SCRATCH/'filter_subset'
REF=W/'reference_data/mm10_full/mm10.fa'


def build():
    subprocess.run(['g++','--version'],check=True)
    command=['g++','-std=c++17','-O3','-Wall','-Wextra','-o',str(EXE),'filter_subset.cpp','-lz']
    print(command)
    subprocess.run(command,check=True)
    print('C++ source',hash_file(HERE/'filter_subset.cpp'),'binary',hash_file(EXE))


def rc(seq):
    return seq[::-1].translate(str.maketrans('ACGT','TGCA'))


def test():
    # Both strands, discordant CH filtering, overlapping mates and one duplicate.
    rng=np.random.default_rng(182716)
    template=''.join(rng.choice(list('ACGT'),12000))
    path=SCRATCH/'fixture.fa'
    path.write_text('>chr1\n'+template+'\n')
    pysam.faidx(str(path))
    pairs=[];truth=[]
    for rev in range(2):
        strand=rc(template) if rev else template
        for flag,index in enumerate([[],[1],[1,4,7],[1,2,3]]):
            start=500+flag*800
            width=220 if flag%2 else 280
            original=strand[start:start+width+1]
            ch=[j for j,b in enumerate(original[:100]) if b=='C' and original[j+1]!='G']
            protected={ch[j] for j in index}
            bisulfite=[]
            for i,nt in enumerate(original[:-1]):
                if nt=='C':
                    if original[i+1]=='G' and (i<125 or width-i<=125):
                        pos=len(strand)-2-(start+i) if rev else start+i
                        truth.append((pos,rev,i%2,flag,len(pairs)+1))
                        if i%2:protected.add(i)
                    if i not in protected:nt='T'
                bisulfite.append(nt)
            pairs.append((''.join(bisulfite[:125]),rc(''.join(bisulfite[-125:]))))
    pairs.extend([pairs[0],(pairs[0][0],pairs[-1][1]),('N'*125,pairs[0][1])])
    for j in range(2):
        with gzip.open(SCRATCH/f'fixture_{j+1}.fastq.gz','wt') as f:
            for k,seq in enumerate(pairs):
                f.write(f'@test{k+1}\n{seq[j]}\n+\n'+'I'*125+'\n')
    subprocess.run([EXE,path,SCRATCH/'fixture.tsv',SCRATCH/'fixture'],check=True)
    qc=read(SCRATCH/'fixture.tsv')
    assert (qc.distinct==8).all() and (qc.pairs==11).all() and (qc.fragments==2).all()
    cols=['pos','strand','m','filter','fragment']
    found=read(SCRATCH/'fixture_cg.tsv.gz')
    assert set(found.chrom)=={'chr1'}
    assert sorted(truth)==sorted(found[cols].itertuples(index=False,name=None))
    print('validated',len(found),'synthetic CG calls on both strands and all four exclusion flags')


def verify_reference():
    print(REF,hash_file(REF),hash_file(Path(str(REF)+'.fai')))
    with pysam.FastaFile(str(REF)) as full, pysam.FastaFile(str(FA)) as common:
        assert len(full.references)==66
        for c in AUTO:
            assert full.fetch(c).upper()==common.fetch(c).upper()
    print('autosomes identical to original reference')


def main():
    build()
    test()
    verify_reference()
    manifest=read(OUT/'raw_inputs.tsv')
    assert manifest.run.nunique()==4 and len(manifest)==8
    for row in manifest.itertuples():assert hash_file(SCRATCH/row.file)==row.sha256
    paths=[SCRATCH/k for k in manifest.run.unique()]
    args=[EXE,REF,OUT/'raw_qc.tsv',*paths]
    print(list(map(str,args)))
    subprocess.run(args,check=True)
    qc=read(OUT/'raw_qc.tsv')
    expected=read(OUT/'raw_metadata.tsv').set_index('run_accession')
    result=[]
    for run,t in qc.groupby('run'):
        assert t['filter'].tolist()==[0,1,2,3]
        assert (t.pairs==expected.at[run,'read_count']).all()
        assert (t.bases==expected.at[run,'base_count']).all()
        assert (t.distinct==t.fragments.sum()).all()
        file=SCRATCH/(run+'_cg.tsv.gz')
        result.append(dict(run=run,calls=t.cg.sum(),bytes=file.stat().st_size,sha256=hash_file(file)))
        print(t.to_string(index=False))
    write(pd.DataFrame(result),OUT/'raw_outputs.tsv')


if __name__=='__main__':main()
