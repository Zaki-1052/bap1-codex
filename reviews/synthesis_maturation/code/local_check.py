# reviews/synthesis_maturation/code/local_check.py
"""Use a fresh folder containing only the minimal portable files to verify the headline account."""
from pathlib import Path
import os,sys,shutil,subprocess,tempfile
base=Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory(dir=os.environ['TMPDIR'],prefix='local_') as d:
    out=Path(d)
    for k in ['code','results']:(out/k).mkdir()
    code=['check_windows.py','verify.py']
    data=['extended_levels.tsv','figure_samples.tsv','figure_values.tsv','extended_changes.tsv','extended_bounds.tsv','extended_sums.tsv.gz',
          'cg_assignments.tsv.gz','cg_bounds.tsv','cac_assignments.tsv.gz','cac_bounds.tsv','conditional_assignments.tsv',
          'conditional.tsv','figure_windows.parquet','figure_weights.parquet','figure_ids.tsv']
    for section,files in [('code',code),('results',data)]:
        for f in files:shutil.copyfile(base/section/f,out/section/f)
    print('Portable inputs',len(data),'bytes',sum((out/'results'/f).stat().st_size for f in data))
    env={k:os.environ[k] for k in ['TMPDIR','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','PYTHONDONTWRITEBYTECODE']}
    for f in code:
        subprocess.run([sys.executable,'-B','-I',str(out/'code'/f)],check=True,cwd=out,env=env)
