# investigations/variant/original.py
"""Check adult H2A.Z source alignments against the numbered plotting series and retain proper pairs."""
from common import *
import sys
sys.path.insert(0,str(R/'investigations/fragments'))
from local import one_library,pysam,LIB,DATA
from measure import tracks
from argparse import ArgumentParser

HERE=Path(__file__).resolve().parent
RESULT=HERE/'results'
ROOT=Path(os.environ.get('Z_BAM_DIR','/data/rs_256/workdir/aligned.aug10'))
NAMES=dict(z='H2AZ',zac='H2AZac',zub='H2AZub')

def metadata():
    t=tracks().query("role=='primary' and stage=='adult' and mark in ['z','zac','zub']")
    entries=[]
    for r in t.itertuples():
        short=f'{NAMES[r.mark]}_{r.condition}_{r.replicate}_late'
        raw=ROOT/f'H2AZ_{r.condition}_late_sorted_2/sorted'/f'sorted_{short}_aligned_reads.bam'
        assert raw.name in r.path
        with pysam.AlignmentFile(raw,'rb') as f:
            assert f.has_index() and f.header['HD']['SO']=='coordinate'
            assert all(f.get_reference_length(c)==LENGTHS[c] for c in AUTO)
            pg=[g for g in f.header['PG'] if g['PN']=='bowtie2']
            assert len(pg)==1 and short in pg[0]['CL'] and 'mm10' in pg[0]['CL']
            names=[':'.join(next(f).query_name.split(':')[:4]) for j in range(100)]
            assert len(set(names))==1
            n=f.mapped+f.unmapped
            assert n>0 and n%2==0
            entries.append(dict(name=f'variant_{r.mark}_{r.condition}_{r.replicate}',accession='lab_bam',
                track=r.track,mark=r.mark,condition=r.condition,replicate=r.replicate,flowcell_lane=names[0],
                bam=str(raw),size=raw.stat().st_size,mtime_ns=raw.stat().st_mtime_ns,
                order='coordinate',bowtie=pg[0]['VN'],aligned_records=n,unmapped=f.unmapped))
    d=pd.DataFrame(entries)
    assert len(d)==34 and d.name.is_unique
    print(d[['name','flowcell_lane','bowtie','aligned_records','unmapped']].to_string(index=False),flush=True)
    write(d,RESULT/'bam_metadata.tsv')
    return d

if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--metadata-only',action='store_true')
    p.add_argument('--marks',nargs='+',default=['z'],choices=list(NAMES))
    p.add_argument('--single')
    args=p.parse_args()
    if args.metadata_only:metadata()
    else:
        data=read(RESULT/'bam_metadata.tsv')
        for key in args.marks:
            sel=data[data.mark==key]
            if args.single:sel=sel[sel.name.eq(args.single)]
            assert len(sel)
            rows=[]
            for r in sel.itertuples():
                f=Path(r.bam)
                assert f.stat().st_size==r.size and f.stat().st_mtime_ns==r.mtime_ns
                x=one_library(r)
                assert 2*x['all_pairs']==r.aligned_records
                rows.append(x)
            if not args.single:write(pd.DataFrame(rows),RESULT/f'{key}_pairs.tsv')
