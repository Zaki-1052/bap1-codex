# investigations/granule_dna/lambda_qc.py
"""Technical check on the reported lambda spike in the eight TeCAN BS/OxBS lanes."""
from common import *
from concurrent.futures import ThreadPoolExecutor
from argparse import ArgumentParser
import resource,sys,json,gzip

HERE=Path(__file__).resolve().parent
SEQ=HERE.parent/'sequence'
sys.path.insert(0,str(SEQ))
import stream

TAB=HERE/'results'
BASE=W/'retained/granule_dna'
stream.DEST=BASE/'controls'
stream.CACHE=W/'scratch/granule_dna/controls'
PROGRAM=stream.PROGRAM
assert PROGRAM==W/'retained/sequence/gu/stream_controls'


def run_lane(r):
    assert r.cycles==151 and r.spots>2_000_000
    doc=stream.stage(r,'prefix')
    log=doc['label']
    assert log['start']==1 and log['end']==2_000_000 and log['run']==r.run
    p=stream.DEST/(r.run+'_prefix')
    # The streams must be identical to the earlier mouse calculation.
    prefix=(p/'raw.probe').read_bytes()
    source=(BASE/'blocks'/r.run/'1/probe.tab').read_bytes()
    assert b''.join(source.splitlines(keepends=True)[:1024])==prefix
    calls=pd.read_parquet(p/'calls.parquet',use_threads=False)
    assert set(calls.name)<=set(['plasmid_puc19c','phage_lambda'])
    z=calls[calls.name=='phage_lambda'].copy()
    # Avoid start/end cycles and base calls close to fragment ends.
    ok=z.phred.ge(20) & z.cycle.between(15,135) & z.offset.ge(15) & z.offset.lt(z.length-15)
    x=z[ok].copy()
    # Verify a subset of the counted positions using the literal reference and mates.
    ref={}
    for item in stream.REF.read_text().split('>')[1:]:
        data=item.splitlines()
        ref[data[0].split()[0]]=''.join(data[1:]).upper()
    bases=ref['phage_lambda']
    assert len(bases)==48502
    for mate in [1,2]:
        f=p/f'raw_{mate}.fq'
        reads={}
        with f.open() as handle:
            for s in handle:
                code=int(s.split('.')[1])
                seq=next(handle).strip()
                assert next(handle).startswith('+')
                phred=next(handle).strip()
                reads[code]=seq,phred
        sub=x[x.mate==mate]
        for row in sub.iloc[::max(1,len(sub)//1000)].itertuples():
            assert bases[row.pos0]==('G' if row.reverse else 'C')
            assert row.cg==int(bases[row.pos0-1]=='C' if row.reverse else bases[row.pos0+1]=='G')
            seq,phred=reads[row.spot]
            assert ord(phred[row.cycle])-33==row.phred
            assert seq[row.cycle]==(('C' if row.retained else 'T') if mate==1 else ('G' if row.retained else 'A'))
    rows=[]
    for tag,a in [('both',x),('Q30',x[x.phred>=30]),('R1',x[x.mate==1]),('R2',x[x.mate==2]),
                  ('endpoints',x.drop_duplicates(['start','length','reverse','pos0']))]:
        b=a.drop_duplicates(['spot','pos0'])
        for side in ['both',0,1]:
            group=b if side=='both' else b[b.reverse==side]
            for c,mode in enumerate(['CH','CG']):
                h=group[group.cg==c]
                assert len(h)>0 and h.retained.between(0,1).all()
                rows.append(dict(age=r.stage,chem=r.channel,run=r.run,gsm=r.gsm,rule=tag,strand=side,
                     context=mode,spots=log['end'],lambda_fragments=z.spot.nunique(),support=h.spot.nunique(),
                     sites=h.pos0.nunique(),calls=len(h),retained=h.retained.sum(),pct=100*h.retained.mean()))
    details=dict(run=r.run,gsm=r.gsm,source=r.archive,first=log['start'],last=log['end'],
                 probe_bytes=len(prefix),probe=hash_file(p/'raw.probe'),calls=hash_file(p/'calls.parquet'),
                 receipt=hash_file(p/'complete.json'))
    return rows,details


def main():
    parser=ArgumentParser()
    parser.add_argument('--workers',type=int,default=4,choices=range(1,9))
    args=parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    for p in [PROGRAM,stream.REF,SEQ/'stream.py',SEQ/'stream_controls.cpp',SEQ/'check_em.cpp',TAB/'runs.tsv']:
        print(p,hash_file(p))
    runs=read(TAB/'runs.tsv')
    assert len(runs)==8 and runs.run.is_unique
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results=list(pool.map(run_lane,runs.itertuples()))
    stats=pd.DataFrame([r for y,d in results for r in y])
    write(stats,TAB/'control_calls.tsv')
    write(pd.DataFrame([d for y,d in results]),TAB/'control_ranges.tsv')
    print(stats[(stats.rule=='both')&(stats.strand=='both')].to_string(index=False))
    sums=stats.groupby(['age','chem','rule','strand','context'],sort=False)[['calls','retained']].sum().reset_index()
    sums['pct']=100*sums.retained/sums.calls
    write(sums,TAB/'control_by_assay.tsv')
    print(sums[sums.strand=='both'].to_string(index=False))


if __name__=='__main__':main()
