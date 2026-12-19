# investigations/masking/share_trim.py
"""Freeze an already completed trim step across the two mapping jobs while both use the same scratch disk."""
import os
from remap import *
import stat

def prepare(run):
    source=W/'scratch/fragments'/run
    dest=TEMP/run
    digest=RECORD/(run+'_trim.json')
    assert digest.is_file()
    prior=json.loads(digest.read_text())
    if (ARCHIVE/(run+'_complete.json')).exists():raise ValueError('already completed '+run)
    assert prior['run']==run
    assert str(source.resolve())==str(source) and str(dest.resolve())==str(dest)
    dest.mkdir(exist_ok=True)
    target=ARCHIVE/digest.name
    for tag,v in prior['hashes'].items():
        assert tag==Path(tag).name and tag.endswith(('.trim1.fq.gz','.trim2.fq.gz'))
        src=source/tag
        out=dest/tag
        if not out.exists():
            assert stat.S_ISREG(src.lstat().st_mode) and src.stat().st_dev==dest.stat().st_dev
            # Both paths are disposable regular files under work/scratch. Completed
            # chunks are immutable and each job only unlinks its own directory entry.
            os.link(src,out,follow_symlinks=False)
        assert not out.is_symlink() and stat.S_ISREG(out.lstat().st_mode)
        assert hash_file(out)==v
        if src.exists():assert os.path.samefile(out,src)
    if target.exists():assert json.loads(target.read_text())==prior
    else:align.save(target,prior)
    assert hash_file(digest)==hash_file(target)
    print('verified',run,len(prior['hashes']),prior['filtered_pairs'],hash_file(digest),flush=True)


if __name__=='__main__':
    r=ArgumentParser()
    r.add_argument('name')
    opt=r.parse_args()
    assert opt.name in read(META).run_accession.values
    prepare(opt.name)
