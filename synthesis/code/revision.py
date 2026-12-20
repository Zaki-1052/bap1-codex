# synthesis/code/revision.py
"""Recover the named Git snapshot and test the distributed study in a fresh private folder."""
from pathlib import Path
import hashlib
import os
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parents[2]
GIT=['git','-C',str(ROOT),'-c','gc.auto=0']
SCRATCH=Path(os.environ['WORK'])/'scratch'
if not __debug__:
    raise RuntimeError('Do not use optimization flags')

def digest(p):
    with p.open('rb') as fd:
        return hashlib.file_digest(fd,'sha256').hexdigest()

def main():
    version=sys.argv[1]
    assert 7<=len(version)<=40 and set(version)<=set('0123456789abcdef')
    commit=subprocess.check_output(GIT+['rev-parse','--verify',version+'^{commit}'],text=True).strip()
    files=subprocess.check_output(GIT+['ls-tree','-r','--name-only','-z',commit]).split(b'\0')[:-1]
    assert not any(k.startswith(b'preflight/') or k==b'opus-transcript.md' for k in files)
    assert shutil.disk_usage(SCRATCH).free>62*1024**3
    print('Recovering',commit,len(files),'tracked files',flush=True)
    with TemporaryDirectory(dir=SCRATCH,prefix='phase_two_check_') as temp:
        work=Path(temp)
        base=work/'research';base.mkdir()
        with subprocess.Popen(GIT+['archive','--format=tar',commit],stdout=subprocess.PIPE) as pipeline:
            subprocess.run(['tar','--extract','--file=-','--directory',str(base)],stdin=pipeline.stdout,check=True)
            assert pipeline.wait()==0
        nbytes=0
        for name in files:
            p=base/os.fsdecode(name)
            assert p.is_file() and not p.is_symlink(),name
            nbytes+=p.stat().st_size
        print('All files recovered',nbytes,'bytes',flush=True)
        before={}
        for f in ['SYNTHESIS.md','Synthesis.html','Synthesis.pdf','synthesis/genes.html','synthesis/data/brief_contacts.tsv',
                  'synthesis/data/reader.tsv','Review.pdf','Review.html','FINDINGS.md','OPUS_REPORT.md','reviews/FABLE_REVIEW.md']:
            before[f]=digest(base/f)
            print('read',before[f],f)
        # Inputs for this check come from the downloaded directory. The external
        # interpreters are the only special laboratory paths passed to the programs.
        env=dict(TMPDIR=temp,HOME=temp,XDG_CACHE_HOME=temp,MPLCONFIGDIR=temp,MPLBACKEND='Agg',
                 LANG='C.UTF-8',PYTHONNOUSERSITE='1',PATH=os.path.dirname(sys.executable)+':/usr/bin:/bin',
                 OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',
                 JOBLIB_MULTIPROCESSING='0')
        def run(name,*args,py=sys.executable):
            cmd=[str(py),'-Bu',name,*args]
            print('execute',*cmd,flush=True)
            proc=subprocess.run(cmd,cwd=base,env=env)
            print('result',name,proc.returncode,flush=True)
            proc.check_returncode()
        for f in ['verification/check.py','verification/report_tables.py','synthesis/code/verify.py',
                  'synthesis/code/verify_mutant.py','synthesis/code/verify_chemistry.py','synthesis/code/brief.py']:
            run(f)
        current=['README.md','SYNTHESIS.md','REPRODUCE.md','STATUS.md','CONTINUATION.md','memory/MEMORY.md',
                 'memory/delegates.md','memory/hypotheses.md','memory/communications.md','literature/synthesis.md',
                 'investigations/discordance','investigations/gene_contacts','synthesis']
        current.extend(sorted(str(p.relative_to(base)) for p in (base/'reviews').glob('synthesis*') if p.is_dir()))
        run('code/review/local_links.py',*current)
        run('synthesis/code/reader.py',py=Path(os.environ['MARINER'])/'bin/python')
        for f,h in before.items():
            assert digest(base/f)==h,f
        print('Rebuilds byte-identical to the 4-page PDF, plotted Hi-C values, reader and source manifest. Earlier documents unchanged.')
        run('synthesis/code/reader_test.py')
        run('synthesis/code/explore_test.py')
        run('synthesis/code/files.py')
    print('Temporary directory removed. All release checks passed.')

if __name__=='__main__':
    main()
