# investigations/polycomb/code/one_chunk.py
"""Run one unfinished public H3K27me3 stage. Isolating each step limits work lost on shell evictions."""
from checkpoint_me3 import *

def step():
    assert sys.byteorder=='little'
    assert hash_file(SOURCE)=='5f1fa947f02b0f67c06aeedf402e30d8511ef181cb89c5c3cabb2b8d9deed9cc'
    if shutil.disk_usage(SCR).free<68*1024**3:raise RuntimeError('disk space')
    d=read(TAB/'public_me3.tsv')
    assert len(d)==8
    rec=[]
    for r in d.itertuples(index=False):
        info=TAB/(r.accession+'_aligned.json')
        if info.is_file():
            z=json.loads(info.read_text())
            assert z['label']==r.label and z['bytes']==(WORK/(r.accession+'.parquet')).stat().st_size
            rec.append(z)
            continue
        folder=SCR/r.accession
        folder.mkdir(exist_ok=True)
        os.environ['TMPDIR']=str(folder)
        prepared=TAB/(r.accession+'_trimmed.json')
        if not prepared.exists():
            # Existing incomplete chunks from a failed fastp attempt are reproducible. Original mates are rechecked.
            log('preparing',r.accession)
            prepare(r,folder)
            return False
        data=json.loads(prepared.read_text())
        for part in data['parts']:
            if not (folder/(part+'.json')).exists():
                for i in [1,2]:
                    name=f'{part}.trim{i}.fq.gz'
                    assert hash_file(folder/name)==data['files'][name]
                log('aligning',r.accession,part)
                chunk(folder,part)
                return False
        # All chunks already processed. Recheck every hash during aggregation.
        log('packing',r.accession)
        one_sample(r)
        return False
    assert len(rec)==8
    for z in rec:
        assert hash_file(WORK/(z['accession']+'.parquet'))==z['hash']
    write(pd.DataFrame(rec),TAB/'raw_me3_summary.tsv')
    log('all eight verified')
    return True

if __name__=='__main__':print('finished' if step() else 'more',flush=True)
