# investigations/masking/remap_shared.py
"""Run remap.py using only completed, already staged reads in private scratch.

The default disk check reserves room for downloading and converting new
mates. This wrapper refuses new transfers, and checks for space for the
alignment records and Parquet output for this one library.
"""
from remap import *
import remap


def prohibited(*args,**kwargs):
    raise RuntimeError('Missing staged read files, new downloads are disabled')


def verify_space():
    space=shutil.disk_usage(W).free/1024**3
    if space<53:raise RuntimeError(f'Inspect disk while using staged reads ({space:.2f} GiB)')
    return space


def check():
    assert len(sys.argv)==6 and sys.argv[1:5]==['H2AK119ub_late','--threads',sys.argv[3],'--accessions']
    name=sys.argv[5]
    meta=read(META)
    matched=meta[meta.run_accession==name]
    assert len(matched)==1 and matched.xml_title.str.startswith('H2AK119ub_late_').all()
    path=ARCHIVE/(name+'_trim.json')
    assert hash_file(path)==hash_file(RECORD/path.name)
    t=json.loads(path.read_text())
    assert t['run']==name and t['total_pairs']==matched.spots.item()
    # Up to 67 million 12-byte scratch records and the compressed archive of
    # genomic coordinates. Both are below 2 GiB even when all reads map.
    assert 0<t['filtered_pairs']<=t['total_pairs']<=67000000
    if not (ARCHIVE/(name+'_complete.json')).exists():
        for n in t['hashes']:
            staged=TEMP/name/n
            assert staged.resolve()==staged and staged.is_file() and staged.parent==TEMP/name
    align.log('staged reads',name,hash_file(path),'base',hash_file(Path(remap.__file__)))
    remap.space=verify_space
    align.download=prohibited
    remap.main()


if __name__=='__main__':check()
