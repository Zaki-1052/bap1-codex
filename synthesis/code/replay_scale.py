# synthesis/code/replay_scale.py
"""Rebuild the scale study from the four distributed input tables in a disposable copy."""
from pathlib import Path
import hashlib
import os
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import gzip
import argparse

if not __debug__:
    raise RuntimeError('Run without Python optimization')
ROOT=Path(__file__).resolve().parents[2]
STUDY=Path('investigations/gene_contacts')
REVIEW=Path('reviews/synthesis_scale_check')
CODE=Path('synthesis/code')
PLOTS=Path('synthesis/figures')
DATA=Path('synthesis/data')

def digest(file):
    with file.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def check(a,b):
    if a.suffix=='.gz':
        with gzip.open(a,'rb') as s, gzip.open(b,'rb') as t:
            assert s.read()==t.read(),a
    else:
        assert a.read_bytes()==b.read_bytes(),a

def verify(temp,viewer):
    d=temp/'research'
    def copy(path):
        a=ROOT/path
        assert a.is_file() and not a.is_symlink() and a.resolve().is_relative_to(ROOT)
        (d/path).parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(a,d/path)
        print('copy',path,digest(a),flush=True)
    copy(Path('investigations/acquisition/results/libraries.tsv'))
    for name in ['grid.parquet','scale_input.parquet','secondary.parquet']:
        copy(STUDY/'results'/name)
    for path in [*sorted((ROOT/STUDY/'code').glob('*.py')),ROOT/REVIEW/'verify.py',ROOT/REVIEW/'qualify.py',
                 ROOT/CODE/'figures.py',ROOT/CODE/'contrast_figure.py']:
        copy(path.relative_to(ROOT))
    (d/PLOTS).mkdir(exist_ok=True)
    (d/DATA).mkdir(exist_ok=True)
    env={k:v for k,v in os.environ.items() if k in ['PATH','LD_LIBRARY_PATH','LANG','LC_ALL']}
    env.update(TMPDIR=str(temp),HOME=str(temp),MPLCONFIGDIR=str(temp),MPLBACKEND='Agg',
               OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',
               XDG_CACHE_HOME=str(temp),PYTHONNOUSERSITE='1',JOBLIB_MULTIPROCESSING='0')
    def run(name):
        print('command',sys.executable,'-Bu',name,flush=True)
        ret=subprocess.run([sys.executable,'-Bu',str(name)],cwd=d,env=env,check=False,capture_output=True,text=True)
        if ret.returncode:
            print(ret.stdout,ret.stderr)
            raise RuntimeError((name,ret.returncode))
        if ret.stderr: print(ret.stderr)
        print('exit',ret.returncode,ret.stdout.strip().splitlines()[-1],flush=True)
    for k in ['scale_change','scale_strata','scale_counts','scale_support','scale_joint','scale_bound_check']:
        run(STUDY/'code'/(k+'.py'))
    for k in ['verify','qualify']:
        run(REVIEW/(k+'.py'))
    run(CODE/'contrast_figure.py')
    if viewer:
        for path in [CODE/'explore.py',CODE/'explore.html.in',Path('results/core/genes.tsv.gz'),STUDY/'results/states.parquet']:
            copy(path)
        run(CODE/'explore.py')
    count=0
    patterns=[STUDY/'results/scale_*',STUDY/'results/fifth_samples*',REVIEW/'*.tsv',DATA/'*',PLOTS/'*',Path('synthesis/genes.html')]
    for pattern in patterns:
        for a in sorted(d.glob(str(pattern))):
            rel=a.relative_to(d)
            if a.name=='scale_input.parquet':
                continue
            check(a,ROOT/rel)
            print('match',rel,digest(a))
            count+=1
    y=d/STUDY/'results'
    for tail in ['.tsv.gz','_range.tsv']:
        check(y/('scale_joint'+tail),ROOT/STUDY/'results'/('scale_ipm'+tail))
    print('Full and interior-point validation agree. Matched',count,'files.')
    assert count>=30

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--viewer',action='store_true',help='Also render the standalone gene explorer')
    opts=parser.parse_args()
    with TemporaryDirectory(dir=os.environ['TMPDIR'],prefix='scale_replay_') as folder:
        verify(Path(folder),opts.viewer)
