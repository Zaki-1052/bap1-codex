# synthesis/code/isolated.py
"""Run the central test from a new directory with only the published input list."""
from pathlib import Path
import shutil
import os
import hashlib
import tempfile
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[2]
LIST='synthesis/data/verify.sha256'
CHECK='synthesis/code/verify.py'
PLOT='synthesis/code/figures.py'


def main():
    manifest=(ROOT/LIST).read_text().splitlines()
    files=[line.split('  ',1)[1] for line in manifest]+[LIST,CHECK,PLOT]
    assert len(files)==44
    with tempfile.TemporaryDirectory(dir=os.environ['TMPDIR']) as work:
        base=Path(work)/'download'
        for name in files:
            p=ROOT/name
            assert p.is_file() and not p.is_symlink() and p.resolve().is_relative_to(ROOT)
            (base/name).parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(p,base/name)
        env={k:v for k,v in os.environ.items() if k in ('PATH','LD_LIBRARY_PATH','LANG','LC_ALL')}
        env.update(HOME=work,TMPDIR=work,MPLCONFIGDIR=work,XDG_CACHE_HOME=work,MPLBACKEND='Agg',
                   OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
        print('Independent copy',len(files),'files, no lab variables',flush=True)
        subprocess.run([sys.executable,'-I','-B',CHECK],env=env,cwd=base,check=True)
        subprocess.run([sys.executable,'-I','-B',PLOT],env=env,cwd=base,check=True)
        for path in sorted((base/'synthesis/figures').glob('*')):
            stored=ROOT/path.relative_to(base)
            assert path.read_bytes()==stored.read_bytes(),path
            print('Figure reproduced',path.name,hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
        assert len(list((base/'synthesis/figures').iterdir()))==12
        for f in (base/'synthesis/data').glob('*.tsv'):
            assert (ROOT/f.relative_to(base)).read_bytes()==f.read_bytes(),f
        # Alter just a label in this disposable copy. The recalculation should reject it.
        tst=base/'synthesis/data/position.tsv'
        text=tst.read_text()
        swap=text.replace('F1\tF2\tM1\tM2','F2\tF1\tM1\tM2')
        assert swap!=text
        tst.write_text(swap)
        ret=subprocess.run([sys.executable,'-I','-B',CHECK],cwd=base,env=env,text=True,capture_output=True)
        assert ret.returncode!=0 and 'AssertionError' in ret.stderr and 'positions' in ret.stderr
        print('Control label exchange rejected by the spatial calculation, exit',ret.returncode)
    print('Clean-copy check passed.')


if __name__=='__main__':
    main()
