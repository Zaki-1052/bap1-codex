# investigations/polycomb/code/conway_reference.py
"""Prepare the fly spike-in assembly and independently verify the two alignment references."""
from conway_geo import *
from checkpoint_me3 import BIN,INDEX,cmdline
import subprocess,shutil,gzip,json,hashlib,pysam

STEM='GCF_000001215.4_Release_6_plus_ISO1_MT'
FLY=SRC/'dm6'
def inspect(name,base):
    cmd=[BIN/'bowtie2-inspect','--summary',base]
    result=subprocess.run(cmdline(cmd),capture_output=True,check=True,text=True)
    lines=[x.split('\t') for x in result.stdout.splitlines()]
    print(name,[x for x in lines if not x[0].startswith('Sequence-')],flush=True)
    lengths={x[1].split(' ')[0]:int(x[2]) for x in lines if x[0].startswith('Sequence-')}
    rows=[]
    for f in sorted(base.parent.glob(base.name+'.*.bt2')):
        rows.append(dict(organism=name,path=f,sha256=hash_file(f),bytes=f.stat().st_size))
    assert len(rows)==6
    return lengths,rows
def prepare():
    archive=SRC/f'{STEM}_genomic.fna.gz'
    report=SRC/f'{STEM}_assembly_report.txt'
    checks={x.split()[1][2:]:x.split()[0] for x in (SRC/'dm6_md5sum.txt').read_text().splitlines() if x.strip()}
    for f in [archive,report]:
        with f.open('rb') as h:assert checks[f.name]==hashlib.file_digest(h,'md5').hexdigest()
    match=read(report,comment='#',header=None)
    assert match[4].is_unique and match[6].is_unique and match[5].eq('=').all()
    lookup=dict(zip(match[6],match[8]))
    assert sum(lookup.values())==143726002 and len(lookup)==1870
    dest=Path(os.environ['TMPDIR'])/'conway_dm6.fa'
    seen={}
    with pysam.FastxFile(str(archive),persist=False) as sequence,dest.open('w') as out:
        for r in sequence:
            assert r.name in lookup and r.name not in seen and len(r.sequence)==lookup[r.name]
            seen[r.name]=len(r.sequence)
            out.write('>'+r.name+'\n'+r.sequence+'\n')
    assert seen==lookup
    print('Drosophila',len(seen),'sequences',sum(seen.values()),'bp',hash_file(dest),flush=True)
    if not (TAB/'conway_reference.tsv').exists():
        subprocess.run(cmdline([BIN/'bowtie2-build','--threads','1','--seed','1','-f',dest,FLY]),
                       cwd=SRC,check=True)
    fly,files=inspect('fly',FLY)
    mouse,b=inspect('mouse',INDEX)
    assert fly==lookup and len(mouse)==66 and not set(mouse)&set(fly)
    assert all(mouse[c]==LENGTHS[c] for c in AUTO+['chrX','chrY','chrM'])
    print('mouse chromosomes',len(mouse),'all major lengths match',flush=True)
    write(pd.DataFrame(files+b),TAB/'conway_reference.tsv')
    write(pd.DataFrame(dict(refseq=match[6],genbank=match[4],ucsc=match[9],length=match[8])),TAB/'conway_fly.tsv')
    dest.unlink()
if __name__=='__main__':prepare()
