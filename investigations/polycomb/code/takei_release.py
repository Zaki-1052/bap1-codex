# investigations/polycomb/code/takei_release.py
"""Release a verified, reproducible source archive from our scratch directory only."""
import argparse
import json
from pathlib import Path
import os
import shutil
import hashlib

from takei_archive import verified,note,SOURCES
from helpers import TAB,RET,SCRATCH,hash_file,read
from takei_rebuild import record,SPOTS

def release(rep,remove):
    alias=f'rep{rep}'
    report=TAB/f'takei_release_rep{rep}.json'
    source=verified(alias)
    expected_name,expected_md5,expected_n=SOURCES[alias]
    assert source==SCRATCH/'takei'/expected_name and source.is_file() and not source.is_symlink()
    assert source.parent.resolve()==SCRATCH.resolve()/'takei'
    q=json.loads(note(alias).read_text())
    assert q['md5']==expected_md5 and q['bytes']==expected_n and len(q['sha256'])==64
    before=shutil.disk_usage(source).free
    print('previously verified original source',q,'current stat',source.stat().st_size,flush=True)
    # The mtime_ns and bytes are both required by verified(). Validate actual
    # retained outputs anew, including all checksum-linked content and raw fields.
    derived=record(rep)
    info=json.loads(derived.with_suffix('.json').read_text())
    assert hash_file(derived)==info['sha']
    rows=read(TAB/f'takei_spots_rep{rep}.tsv')
    assert rows.fov.is_unique and len(rows)==rep+2 and rows.rep.eq(rep).all()
    assert rows.rows.equals(rows.kept) and rows.missing_cells.eq('[]').all()
    assert (rows.n==rows.unassigned+rows.doublet+rows.kept).all()
    for row in rows.itertuples(index=False):
        item=SPOTS/row.file
        proof=item.with_suffix('.json')
        assert hash_file(proof)==info['settings']['inputs'][row.file]
        detail=json.loads(proof.read_text())
        assert detail['source']==hash_file(note(alias))==row.source
        assert detail['rows']==row.rows and detail['sha']==row.sha==hash_file(item)
        print('verified and preserving',item,row.rows,row.sha,flush=True)
    aggregate=[]
    if rep==2:
        joint=record(0)
        other=json.loads(joint.with_suffix('.json').read_text())
        assert hash_file(joint)==other['sha']
        for name in ['counts','median','edge']:
            f=TAB/f'takei_reconstruction_{name}.tsv'
            assert len(read(f))>0
            aggregate.append((str(f),hash_file(f)))
    assert not report.exists()
    action=dict(source=q,archive=str(source),verified_spots=int(rows.rows.sum()),fields=info,
                stored=str(derived),previous_free_bytes=before,combined=aggregate,removed=remove)
    if remove:
        assert source==verified(alias)
        source.unlink()
        action['after_free_bytes']=shutil.disk_usage(source.parent).free
        report.write_text(json.dumps(action,indent=2))
        print('retired only the compressed reproducible archive',source,action['after_free_bytes'],flush=True)
    else:
        print('dry review',action,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('rep',type=int,choices=[1,2])
    p.add_argument('--remove',action='store_true')
    args=p.parse_args()
    release(args.rep,args.remove)
