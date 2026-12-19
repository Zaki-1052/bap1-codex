# reviews/final/staging_test.py
"""Exercise the collector with a tiny synthetic precomputed chunk and temporary reports."""
from common import W,R,hash_file
from pathlib import Path
from types import SimpleNamespace
import sys,tempfile,json,os,shutil
import numpy as np

sys.path.insert(0,str(R/'investigations/masking'))
import share_trim as stage
from share_trim import align

def check(source_first):
    with tempfile.TemporaryDirectory(prefix='staging_check_',dir=W/'scratch') as td:
        base=Path(td)
        stage.W=base
        stage.TEMP=align.TEMP=base/'scratch/masking/fragments'
        stage.RECORD=base/'lab'
        stage.ARCHIVE=align.DATA=base/'archive'
        align.RET=base/'test_fragments'
        sample='synthetic'
        src=base/'scratch/fragments'/sample
        dest=stage.TEMP/sample
        for folder in (src,dest,stage.RECORD,stage.ARCHIVE,align.RET):folder.mkdir(parents=True,exist_ok=False)
        reports=['fastp.json','fastp.html']
        files=['0001.trim1.fq.gz','0001.trim2.fq.gz']
        for name in files+reports:(src/name).write_text('staging test '+name)
        meta=dict(run=sample,route='synthetic',total_pairs=1,filtered_pairs=1,pairs=['0001'],
                  hashes={f:hash_file(src/f) for f in files})
        receipt=stage.RECORD/(sample+'_trim.json')
        receipt.write_text(json.dumps(meta,indent=2))
        print('mapper',hash_file(Path(align.__file__)),'sharing',hash_file(Path(stage.__file__)))
        assert hash_file(Path(align.__file__))==json.loads((R/'investigations/masking/results/full/implementation.json').read_text())['engine']
        stage.prepare(sample)
        stage.prepare(sample)  # restart
        for name in files+reports: assert (src/name).samefile(dest/name)
        # The laboratory-reference collector may finish before the alternate one.
        if source_first:
            for name in files+reports:(src/name).unlink()
        for name in files+reports: assert (dest/name).read_text()=='staging test '+name
        frag=np.zeros(1,dtype=align.FRAG)
        frag['ch']=1;frag['mapq']=36;frag['span']=105;frag['left']=3000200
        f=dest/'0001.bin'
        frag.tofile(f)
        chk=dict(chunk='0001',sha256=hash_file(f),all_pairs=1,proper=1,autosomes=1,mapq30=1,sex_x=0,sex_y=0,disagree_tlen=0)
        (dest/'0001.json').write_text(json.dumps(chk))
        row=SimpleNamespace(run_accession=sample,filename1='fixtureR1.fastq.gz',filename2='fixtureR2.fastq.gz',
                      public_name='fixture',tissue='cerebellum',library_layout='PAIRED',comment='CUT&RUN mock',spots=1)
        # No large data are acquired. Refuse a broken input hash even on a cached alignment.
        align.free=lambda:shutil.disk_usage(base).free/2**30
        path=dest/files[0]
        save=path.read_bytes()
        path.write_bytes(b'fail if consumed')
        try:align.collect(row,4)
        except AssertionError:print('Rejected changed mate')
        else:raise ValueError('Expected an input hash failure')
        assert not (align.DATA/(sample+'_complete.json')).exists()
        path.write_bytes(save)
        align.collect(row,4)
        align.collect(row,4)
        proof=json.loads((align.DATA/(sample+'_complete.json')).read_text())
        assert proof['all_pairs']==1 and proof['sha256']==hash_file(align.RET/(sample+'.parquet'))
        assert all(not (dest/n).exists() for n in files+reports+['0001.bin'])
        if not source_first:
            for name in files+reports:
                assert (src/name).read_text()=='staging test '+name
                (src/name).unlink()
        print('Verified cleanup with source first:',source_first)


if __name__=='__main__':
    check(True)
    check(False)
