# investigations/nuclear/maps.py
"""Acquire merged GEO maps for selected comparisons and extract verified observed 25 kb matrices."""
from sources import *
import h5py,json,shutil,shlex,argparse
from datetime import datetime,timezone

DATA=CACHE/'hic'
TEMP=W/'scratch/nuclear'
for directory in [DATA,TEMP]:directory.mkdir(exist_ok=True,parents=True)
CONDA=os.environ.get('CONDA_EXE','/home/ubuntu/miniconda3/bin/conda')
PREFIX=os.environ.get('HICTK_PREFIX','/home/ubuntu/miniconda3/envs/hictk')
HICTK=[CONDA,'run','--no-capture-output','--prefix',PREFIX,'hictk']
IDS=['d8_ctrl_m6','d8_etv1KD','d14_ctrl_NovaXP_setA','d14_etv1KD_NovaXP_setA',
     'd8_brd4KD','d8_top1-2bKD','d14_brd4KD_NovaXP_setB','d14_ubash3b_e123_KD_NovaXP_setC']
def run(args,capture=False):
    cmd=list(map(str,args))
    print(datetime.now(timezone.utc).isoformat(),shlex.join(cmd),flush=True)
    return subprocess.run(cmd,check=True,text=True,cwd=TEMP,stdout=subprocess.PIPE if capture else None).stdout
def space():
    return shutil.disk_usage(DATA).free/1024**3

def get_map(accession):
    f='GSE339018_'+accession+'.allValidPairs.hic'
    t=read(TAB/'series_sources.tsv')
    uri=t.loc[t.name.eq(f),'source'].item()
    assert uri==FTP+'/GSE339nnn/GSE339018/suppl/'+f
    path=TEMP/f
    report=TAB/(accession+'_source.json')
    if report.exists():
        d=json.loads(report.read_text())
        assert d['source']==uri
        if path.exists():
            assert d['sha256']==hash_file(path)
            return d
    r=requests.head(uri,timeout=45)
    r.raise_for_status()
    size=int(r.headers['Content-Length'])
    assert size>100000000
    part=TEMP/(f+'.part')
    if space()<80:
        raise RuntimeError('Check free space before another public map')
    if not path.exists():
        run(['curl','--fail','--silent','--show-error','--retry','5','--location',
             '--connect-timeout','20','--speed-limit','10000','--speed-time','150',
             '--continue-at','-','--output',part,uri])
        assert part.stat().st_size==size
        part.rename(path)
    with path.open('rb') as handle: assert handle.read(4)==b'HIC\0'
    assert path.stat().st_size==size
    data=dict(label=accession,source=uri,file=f,size=size,sha256=hash_file(path))
    if report.exists():assert data==json.loads(report.read_text())
    report.write_text(json.dumps(data,indent=2)+'\n')
    print(data,flush=True)
    return data

def convert(info,res):
    key=info['label']
    src=TEMP/info['file']
    output=DATA/f'{key}.{res}.cool'
    rec=TAB/f'{key}_{res}.json'
    if output.is_file() and rec.is_file():
        prior=json.loads(rec.read_text())
        assert info['sha256']==prior['input'] and prior['sha256']==hash_file(output)
        return prior
    tmp=TEMP/f'{key}.{res}.partial.cool'
    if tmp.exists():tmp.unlink()
    avail=run(HICTK+['dump',src,'--table','resolutions'],True)
    print('resolutions',avail,flush=True)
    assert str(res) in avail.split()
    print('normalization',run(HICTK+['dump',src,'--table','normalizations','--resolution',res],True),flush=True)
    run(HICTK+['validate',src])
    run(HICTK+['convert',src,tmp,'-r',res,'--tmpdir',TEMP])
    run(HICTK+['validate',tmp,'--validate-index','--validate-pixels'])
    with h5py.File(tmp) as h:
        contigs=dict(zip(h['chroms/name'].asstr()[:],h['chroms/length'][:]))
        assert all(contigs.get(c,contigs.get(c[3:]))==LENGTHS[c] for c in AUTO)
        assert h.attrs['bin-size']==res and h.attrs['storage-mode']=='symmetric-upper'
        assert h.attrs['nnz']>0 and h.attrs['sum']>0
        d=dict(label=key,input=info['sha256'],resolution=res,records=int(h.attrs['nnz']),
               total=float(h.attrs['sum']),bins=list(h['bins'].keys()),size=tmp.stat().st_size,
               sha256=hash_file(tmp))
    print(d,flush=True)
    tmp.replace(output)
    rec.write_text(json.dumps(d,indent=2)+'\n')
    return d
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('maps',choices=IDS,nargs='+')
    p.add_argument('--resolution',type=int,default=25000)
    p.add_argument('--obtain-only',action='store_true')
    a=p.parse_args()
    run(HICTK+['--version'])
    for group in a.maps:
        print('begin',group,'free GiB',space(),flush=True)
        record=get_map(group)
        if not a.obtain_only:convert(record,a.resolution)
