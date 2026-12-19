# investigations/granule_dna/tail.py
"""Process late, disjoint blocks concurrently while raw.py processes early blocks.

Only a verified receipt may enter the main tree. A Linux no-replace
rename makes concurrent publication safe even if the other reader
progresses unexpectedly fast. Identical inputs, interpretation and
assembly are checked by the original raw.py before final use.
"""
import raw
from raw import os,ctypes,resource,shutil,ArgumentParser,ThreadPoolExecutor
from raw import KEEP,TMP,status
import errno
from pathlib import Path

ORIGINAL=raw.FILES
STAGED=TMP/'late_ranges'
CACHED=TMP/'late_cache'
RENAME_NOREPLACE=1
AT_FDCWD=-100


def transfer(first,last):
    """Use the Linux libc interface for a no-replace rename on one volume."""
    libc=ctypes.CDLL(None,use_errno=True)
    # This host runs glibc 2.27 without the glibc 2.28 renameat2 wrapper.
    # Use the recorded kernel header number only for the checked x86-64 ABI.
    import re,platform
    assert platform.system()=='Linux' and platform.machine()=='x86_64'
    hdr=Path('/usr/include/x86_64-linux-gnu/asm/unistd_64.h').read_text()
    number=int(re.search(r'#define\s+__NR_renameat2\s+(\d+)',hdr).group(1))
    assert number==316 and first.resolve().is_relative_to(TMP.resolve())
    assert last.resolve().is_relative_to(TMP.resolve()) or last.resolve().is_relative_to(ORIGINAL.resolve())
    fun=libc.syscall
    fun.argtypes=[ctypes.c_long,ctypes.c_int,ctypes.c_char_p,ctypes.c_int,ctypes.c_char_p,ctypes.c_uint]
    fun.restype=ctypes.c_long
    val=fun(number,AT_FDCWD,os.fsencode(first),AT_FDCWD,os.fsencode(last),RENAME_NOREPLACE)
    if val==0:return True
    code=ctypes.get_errno()
    if code==errno.EEXIST:return False
    raise OSError(code,os.strerror(code))


def run():
    parser=ArgumentParser()
    parser.add_argument('--workers',type=int,choices=range(1,9),required=True)
    opts=parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    raw.FILES=STAGED
    raw.TMP=CACHED
    STAGED.mkdir(exist_ok=True,parents=True)
    CACHED.mkdir(exist_ok=True,parents=True)
    for p in [STAGED,CACHED,ORIGINAL]:assert p.resolve()==p
    assert STAGED.stat().st_dev==ORIGINAL.stat().st_dev
    # A no-overwrite check before processing any data.
    import tempfile
    with tempfile.TemporaryDirectory(dir=CACHED) as probe:
        x,y,z=[Path(probe)/s for s in ['x','y','z']]
        x.mkdir();y.mkdir()
        assert not transfer(x,y) and x.exists() and y.exists()
        assert transfer(x,z) and not x.exists() and z.exists()
    refs=raw.identities()
    tasks=list(raw.jobs('all'))
    assert len(tasks)==155 and sum(b-a+1 for r,a,b in tasks)==1213304075
    dest=[ORIGINAL/r.run/str(a) for r,a,b in tasks]
    assert all(x.parent.is_dir() for x in dest)
    assert len(set(dest))==len(dest)
    status('technical acceleration only',opts.workers,refs)
    engine=raw.initialize()
    def one(i):
        if dest[i].exists():return 'already staged or in use'
        # Allow the first worker at least sixteen more untouched targets.
        # Do not stage late blocks if the margin is that small or free space falls.
        if sum(not f.exists() for f in dest[:i])<16:return 'remaining for forward reader'
        if shutil.disk_usage(KEEP).free/2**30<50:return 'declined extra concurrency'
        t=tasks[i]
        record=raw.collect(t,engine,refs)
        src=raw.locate(t[0].run,t[1])
        raw.read_check(src,record['spec'])
        if not transfer(src,dest[i]):
            status('retained verified sibling',i,src)
            return 'forward reader reached block'
        status('verified block transferred',i,dest[i])
        return 'new'
    from collections import Counter
    with ThreadPoolExecutor(max_workers=opts.workers) as pool:
        summary=Counter(pool.map(one,reversed(range(len(tasks)))))
    status('complete',summary)


if __name__=='__main__':run()
