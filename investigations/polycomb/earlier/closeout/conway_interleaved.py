# investigations/polycomb/code/conway_interleaved.py
"""Prepare one following mouse ESC run during alignment of the current run.

This wrapper is for the allocated concurrent worker on the production
instance. The serial reproduction procedure uses conway_align.py alone.
No source, alignment option, order, pair definition, or filter changes.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
import fcntl
import json
import os
from pathlib import Path
import shutil

from conway_align import verified,process
from conway_capacity import tested,workers
from conway_collection import LIMIT,authorized,operation
from conway_reads import (archive,trim,PROFILE,READ_DATA,BASE_DIR,SAMPLES,READS,log,
                          directory,ranges,hash_file)

GIB=1024**3
RELEASE=Path(os.environ['PC'])/'logs/conway_worker_release.tsv'
LIST=list(SAMPLES.itertuples(index=False))
assert PROFILE=='full' and [r.step for r in LIST]==list(range(61))


def permission():
    data=RELEASE.read_text().splitlines()
    assert len(data)==2 and data[0]=='not_before_utc\ttotal_workers\tadditional_esc_preparation_workers'
    stamp,total,extra=data[1].split('\t')
    assert int(total)==9 and int(extra)==1
    earliest=datetime.fromisoformat(stamp)
    assert earliest.tzinfo==timezone.utc
    now=datetime.now(timezone.utc)
    log('Additional worker threshold',stamp,'release file',hash_file(RELEASE),'now',now.isoformat())
    return now>=earliest


def work_for(record):
    folder=BASE_DIR/record.run_accession
    if (READ_DATA/(record.run_accession+'_trim.json')).exists():
        return 'ready',0
    if (folder/'source.json').exists():
        return 'trim',57*GIB
    return 'archive',58*GIB+record.bytes


def prepare(record,kind):
    log('Following ESC preparation begins',record.step,record.run_accession,kind)
    if kind=='archive':
        path=archive(record)
        assert path.stat().st_size==record.bytes
        source=json.loads((directory(record)/'source.json').read_text())
        assert source['md5']==record.md5 and source['mtime']==path.stat().st_mtime_ns
    elif kind=='trim':
        mates,qc=trim(record)
        assert qc['md5']==record.md5 and qc['ranges']==ranges(record) and qc['n']==READS
        assert qc['trimmed']==[hash_file(f) for f in mates]
    else:
        raise ValueError(kind)
    log('Following ESC preparation verified',record.step,record.run_accession,kind)


def choose(current,free):
    state,_=work_for(current)
    if state!='ready' or current.step+1==len(LIST):
        return None
    following=LIST[current.step+1]
    assert current.run_accession!=following.run_accession
    if (READ_DATA/(following.run_accession+'_complete.json')).exists():
        raise RuntimeError('A later profile was already committed out of order')
    state,required=work_for(following)
    if state=='ready':
        return None
    # Allow a further GiB for the concurrent compact alignment records.
    # The ordinary foreground checks inside archive() and trim() still apply.
    log('Following ESC candidate',following.run_accession,state,'free bytes',free,
        'concurrent requirement',required+GIB)
    if free<required+GIB:
        log('No additional preparation this step owing to free space')
        return None
    return following,state


def run(threads,portion,inspection):
    assert 1<=threads<=7 and 100000<=portion<=2000000
    released=permission()
    # The active driver invokes this on one stage at a time. A lock
    # protects against a second invocation if a host signal interrupts it.
    with (BASE_DIR/'interleaved.lock').open('a') as stream:
        fcntl.flock(stream,fcntl.LOCK_EX|fcntl.LOCK_NB)
        current,done=verified()
        if done:
            return True
        log('next',PROFILE,current.step,current.run_accession,current.title)
        assert LIST[current.step].run_accession==current.run_accession
        limit=authorized()
        action=operation(current.step,limit)
        log('Current ESC collection limit',limit,'manifest',hash_file(LIMIT),'mode',action)
        if action=='deferred':
            log('Collection boundary reached. No source was requested.',limit)
            return 'deferred'
        plan=choose(current,shutil.disk_usage(BASE_DIR).free) if action=='eligible' else None
        assert plan is None or plan[0].step<limit
        # The released extra worker can perform either the next preparation
        # or a single extra mapping thread. It cannot perform both.
        allocated=workers(threads,plan,work_for(current)[0]=='ready')
        assert allocated in tested()
        log('ESC step workers','ordinary',threads,'mapping',allocated,'additional staging',int(plan is not None))
        if inspection:
            # Only read existing records. Do not prepare any archive.
            assert choose(current,0) is None
            if plan:
                following,kind=plan
                assert following.step==current.step+1 and kind in ('archive','trim')
            log('Validated acquisition order without requesting data',current.step,'released',released)
            return False
        if not released:
            raise RuntimeError('Concurrent staging requested before the recorded release time')
        if plan is None:
            process(current,allocated,portion)
        else:
            assert allocated==threads
            with ThreadPoolExecutor(max_workers=1) as pool:
                job=pool.submit(prepare,*plan)
                try:
                    process(current,threads,portion)
                finally:
                    job.result()
        return False


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--threads',type=int,required=True)
    p.add_argument('--portion',type=int,required=True)
    p.add_argument('--check',action='store_true')
    a=p.parse_args()
    finished=run(a.threads,a.portion,a.check)
    if not a.check:
        if finished=='deferred':
            print('deferred at collection boundary',flush=True)
        else:
            print('finished' if finished else 'more',flush=True)
