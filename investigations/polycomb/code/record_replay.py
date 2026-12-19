# investigations/polycomb/code/record_replay.py
"""Reproduce surviving early tables with current sources in a separate scratch copy.

Historical plotting layouts and retrieval probes are outside this numerical
audit. Each command is checked against its original invocation. The output
tables are removed only from the private copy before rerunning the stage.
"""
import argparse
import gzip
import hashlib
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from ledger import CODE,ROOT,LOG,RESULTS,digest,save

TESTS={
 'gene_timing':('gene_timing.py',[],['timing_gene*'],8),
 'side_response':('side_response.py',[],['side_effects.tsv','side_libraries.tsv.gz','side_support.tsv.gz',
                                       'side_weights.tsv.gz','side_measures.tsv.gz'],5),
 'side_nonCG_analyze_pilot':('side_noncg_test.py',['pilot'],[],4),
 'side_nonCG_analyze_combined':('side_noncg_test.py',['combined'],[],4),
 'branch_train':('branches.py',['training'],['branch_training_*'],4),
 'k36scale_train':('count_validation.py',['training'],['k36scale_training*','k36scale_genes_training*'],6),
 'forecast_overlap':('forecast.py',['training'],['forecast_training_main_*'],7),
 'k36_split':('k36split.py',['training'],['k36_training_*'],6),
 'ridge':('models.py',['training','ridge'],['training_active_ridge*'],4)}


def contents(file):
    opener=gzip.open if file.name.endswith('.gz') else open
    with opener(file,'rb') as h:
        return hashlib.file_digest(h,'sha256').hexdigest()


def compare(first,second):
    a,b=contents(first),contents(second)
    summary=dict(file=first.name,recorded=a,reproduced=b)
    if a==b:
        return dict(**summary,status='identical_text',max_difference=0.,details='')
    x=pd.read_csv(first,sep='\t')
    y=pd.read_csv(second,sep='\t')
    if set(x)!=set(y) or len(x)!=len(y):
        message=f'missing {sorted(set(x)-set(y))}, added {sorted(set(y)-set(x))}, rows {len(x)} to {len(y)}'
        return dict(**summary,status='structure_changed',max_difference=np.nan,details=message)
    altered=[]
    worst=0.
    for col in x:
        left=x[col];right=y[col]
        if left.equals(right):
            continue
        if pd.api.types.is_numeric_dtype(left) and pd.api.types.is_numeric_dtype(right):
            old=left.to_numpy(dtype='f8')
            new=right.to_numpy(dtype='f8')
            check=np.isfinite(old)&np.isfinite(new)
            worst=max(worst,np.max(abs(old[check]-new[check]),initial=0.))
            if np.allclose(old,new,rtol=1.e-7,atol=1.e-9,equal_nan=True):
                continue
        altered.append(col)
    return dict(**summary,status='different' if altered else 'same_within_tolerance',
                max_difference=worst,details=','.join(altered))


def outputs(script,patterns,args,n):
    if script=='side_noncg_test.py':
        patterns=[f'side_noncg_{args[0]}_{k}' for k in ['effects.tsv','libraries.tsv.gz','centers.tsv','central_libraries.tsv.gz']]
    names=sorted([f.name for pattern in patterns for f in RESULTS.glob(pattern) if f.is_file()])
    if len(names)!=n or len(set(names))!=n:
        raise ValueError(('Check outputs',script,patterns,n,names))
    return names


def source(label,script,args):
    p=LOG/(label+'.log')
    lines=p.read_text(errors='replace').splitlines()
    assert lines[2].startswith('run ') and lines[-1].startswith('exit 0 at ')
    cmd=shlex.split(lines[2][4:])
    k=[i for i,v in enumerate(cmd) if Path(v).name==script]
    assert len(k)==1 and cmd[k[0]+1:]==args
    previous=[s.split('  ',1)[0] for s in lines if s.endswith('/code/'+script) and '  ' in s]
    assert len(previous)==1 and len(previous[0])==64
    return previous[0]


def main(labels):
    tmp=Path(os.environ['TMPDIR'])
    collector=RESULTS/'replay'
    collector.mkdir(exist_ok=True)
    files=[p for p in RESULTS.iterdir() if p.is_file()]
    assert all(not p.is_symlink() for p in files)
    size=sum(p.stat().st_size for p in files)
    if shutil.disk_usage(tmp).free<57*1024**3+size:
        raise RuntimeError('Postpone audit until scratch space is released')
    with TemporaryDirectory(dir=tmp,prefix='early_tables_') as name:
        copy=Path(name)
        scratch=copy/'results'
        scratch.mkdir()
        # Raw sources and common tables remain read-only at their recorded
        # locations. Only the program's own output directory moves.
        for f in files:
            shutil.copy2(f,scratch/f.name)
        env=dict(os.environ)
        env.update(PC=str(copy))
        print('Private comparison directory',copy,'inputs',len(files),size,'bytes',flush=True)
        all_names={p.name for p in files}
        for label in labels:
            script,args,patterns,n=TESTS[label]
            previous=source(label,script,args)
            now=digest(CODE/script)
            expected=outputs(script,patterns,args,n)
            for f in expected:
                (scratch/f).unlink()
            # The original and copied paths are checked separately after the run.
            base={p.name:p.stat().st_mtime_ns for p in scratch.iterdir()}
            cmd=[sys.executable,'-u',str(CODE/script),*args]
            print('Replaying',label,'previous',previous,'current',now,shlex.join(cmd),flush=True)
            subprocess.run(cmd,env=env,check=True)
            present={p.name:p.stat().st_mtime_ns for p in scratch.iterdir()}
            if set(present)!=all_names:
                raise RuntimeError(('Unexpected output set',label,sorted(set(present)^all_names)))
            assert all(present[f]==t for f,t in base.items())
            checks=[]
            for f in expected:
                old=RESULTS/f
                rerun=scratch/f
                result=compare(old,rerun)
                if result['status'] in ['different','structure_changed']:
                    location=collector/(label+'_'+f)
                    if location.exists() and contents(location)!=contents(rerun):
                        raise RuntimeError(('Would overwrite an earlier distinct audit product',location))
                    shutil.copy2(rerun,location)
                checks.append(dict(command=label,script=script,recorded_code=previous,current_code=now,**result))
                shutil.copy2(old,rerun)
            save(checks,'replay_'+label+'.tsv')
            print('Comparison',label,'files',[(r['file'],r['status']) for r in checks],flush=True)
            if any(r['status'] in ['different','structure_changed'] for r in checks):
                raise ValueError(('Inspect changed tables first',label))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('labels',nargs='+',choices=TESTS)
    main(p.parse_args().labels)
