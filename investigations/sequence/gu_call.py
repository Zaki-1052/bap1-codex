# investigations/sequence/gu_call.py
"""Score only the first two million complete read pairs in each compartment of the ENA diagnostic."""
from gu_prefix import *
import subprocess,io
HOME=KEEP/'gu'
REF=M/'biomodal/emseq/EM-seq/assets/methylation_controls.fa'
EXEC=HOME/'check_em'
N=2_000_000
QC_FIELDS=['run','pairs','name','reverse','hit1','hit2','paired']


def inputs(r):
    prefixes=[]
    for mate in [1,2]:
        tag=f'{r.run}_{mate}'
        f=CACHE/(tag+'.prefix')
        stamp=json.loads((HOME/(tag+'_prefix.json')).read_text())
        assert hash_file(f)==stamp['sha256'] and stamp['run']==r.run and stamp['gsm']==r.gsm
        prefixes.append(f)
    return prefixes


def run(r):
    paths=inputs(r)
    file=HOME/(r.run+'_calls.parquet')
    stats=file.with_suffix('.json')
    key=dict(reference=hash_file(REF),program=hash_file(EXEC),pairs=N,run=r.run,
                first=hash_file(paths[0]),second=hash_file(paths[1]))
    if stats.exists():
        meta=json.loads(stats.read_text())
        assert key==meta['key'] and hash_file(file)==meta['sha256']
        print('checked',r.run)
        return meta
    temp=CACHE/(r.run+'_calls.tsv')
    cmd=[EXEC,REF,*paths,r.run,str(N),temp]
    print(' '.join(map(str,cmd)),flush=True)
    result=subprocess.run(cmd,capture_output=True,text=True)
    print(result.stderr,result.stdout,flush=True)
    result.check_returncode()
    t=read(io.StringIO(result.stdout),names=QC_FIELDS,header=None)
    assert len(t)==4 and t.pairs.eq(N).all() and t.run.eq(r.run).all()
    assert not t.duplicated(['name','reverse']).any()
    y=read(temp)
    assert y.spot.between(1,N).all() and y.mate.isin([1,2]).all() and y.errors.between(0,4).all()
    assert y.retained.isin([0,1]).all() and y.cg.isin([0,1]).all() and y.reverse.isin([0,1]).all()
    assert not y.duplicated(['spot','mate','cycle']).any()
    assert (y.cycle==np.where(y.mate==1,y.offset,y.length-1-y.offset)).all()
    assert y.spot.nunique()==t.paired.sum()
    assert set(y.name)<=set(['plasmid_puc19c','phage_lambda'])
    y.to_parquet(file,compression='zstd',index=False)
    assert y.equals(pd.read_parquet(file,use_threads=False))
    meta=dict(key=key,sha256=hash_file(file),bytes=file.stat().st_size,diagnostic=t.to_dict('records'))
    s=stats.with_suffix('.partial')
    s.write_text(json.dumps(meta,indent=2)+'\n');s.replace(stats)
    temp.unlink()
    return meta


def main():
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['sorted_first','whole_first','all'])
    a=p.parse_args()
    selection=roster().query('mate==1')
    if a.mode!='all':
        run_id='SRR16892995' if a.mode=='sorted_first' else 'SRR13360092'
        selection=selection.query('run==@run_id')
    records=[run(r) for r in selection.itertuples()]
    write(pd.DataFrame([row for r in records for row in r['diagnostic']]),TAB/f'gu_hits_{a.mode}.tsv')
    write(pd.DataFrame([dict(**r['key'],sha256=r['sha256'],bytes=r['bytes']) for r in records]),TAB/f'gu_files_{a.mode}.tsv')


if __name__=='__main__':main()
