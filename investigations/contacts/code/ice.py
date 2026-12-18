# investigations/contacts/code/ice.py
"""Use hictk with stdout only. Do not alter the lab Cooler files."""
from common import *
from raw_maps import RAWDIR,cool_path
import h5py
import subprocess
from concurrent.futures import ThreadPoolExecutor
import tempfile
import shutil

def run_sample(pair):
    age,s=pair
    file=cool_path(age,s)
    prefix=os.getenv('HICTK_PREFIX','/home/ubuntu/miniconda3/envs/hictk')
    dest=RAWDIR/f'{age}_{s}_ice.npy'
    cmd=['conda','run','--prefix',prefix,'--no-capture-output','hictk','balance','ice','--mode','cis',
        '--in-memory','--threads','2','--ignore-diags','2','--mad-max','5','--min-nnz','10',
        '--min-count','0','--tolerance','1e-5','--max-iters','500','--stdout','--tmpdir',os.environ['TMPDIR'],str(file)]
    print(age,s,'source',file)
    with tempfile.TemporaryDirectory(dir=os.environ['TMPDIR']) as tmp:
        # This hictk build opens an HDF5 input in writable mode even with --stdout.
        # Always work on a disposable private copy.
        clone=Path(tmp)/'input.cool'
        shutil.copyfile(file,clone)
        cmd[-1]=str(clone)
        print(' '.join(cmd))
        textfile=Path(tmp)/'weights.tsv'
        with textfile.open('w') as f: subprocess.run(cmd,stdout=f,check=True)
        vals=np.loadtxt(textfile)
    with h5py.File(file,'r') as f:
        assert vals.shape==(f.attrs['nbins'],)
        obs=(f['chroms/name'].asstr()[:],f['indexes/chrom_offset'][:])
    # Store hictk's native output. Its multiplication or division convention will be
    # checked empirically against raw marginal counts before use.
    print(age,s,'finite',np.sum(np.isfinite(vals)),np.nanpercentile(vals,[5,50,95]))
    np.save(dest,vals)
    return age,s,int(np.sum(np.isfinite(vals))),len(vals),*np.nanpercentile(vals,[5,50,95])

if __name__=='__main__':
    info()
    subprocess.run(['conda','run','--prefix',os.getenv('HICTK_PREFIX','/home/ubuntu/miniconda3/envs/hictk'),'hictk','--version'],check=True)
    if len(sys.argv)>1:
        assert len(sys.argv)==3
        print(run_sample(tuple(sys.argv[1:])))
    else:
        with ThreadPoolExecutor(max_workers=2) as pool:
            rows=list(pool.map(run_sample,[(age,s) for age in reversed(AGES) for s in SAMPLES]))
        tsv(pd.DataFrame(rows,columns=['age','sample','finite','n','p05','p50','p95']),'ice_diagnostics.tsv')
