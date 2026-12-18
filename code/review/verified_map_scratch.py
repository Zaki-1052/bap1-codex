# code/review/verified_map_scratch.py
"""Release only named public map downloads after validating retained matrices and provenance."""
from common import R,W,hash_file
import argparse,json

def main(release, names):
    for name in names:
        assert '/' not in name and not name.startswith('.')
        root=R/'investigations/nuclear/results'
        original=json.loads((root/(name+'_source.json')).read_text())
        derived=json.loads((root/(name+'_25000.json')).read_text())
        assert original['label']==name==derived['label']
        assert original['file']=='GSE339018_'+name+'.allValidPairs.hic'
        assert original['source'].endswith('/GSE339018/suppl/'+original['file'])
        source=W/'scratch/nuclear'/original['file']
        product=W/'retained/nuclear/hic'/(name+'.25000.cool')
        assert source.parent.resolve()==(W/'scratch/nuclear').absolute() and not source.is_symlink()
        assert original['size']==source.stat().st_size and derived['size']==product.stat().st_size
        assert derived['input']==original['sha256']==hash_file(source)
        assert derived['resolution']==25000 and derived['sha256']==hash_file(product)
        print('verified',source,original['size'],original['sha256'],product,derived['sha256'],flush=True)
        if release:
            source.unlink()
            print('released',source,flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--release',action='store_true')
    a.add_argument('names',nargs='+')
    opts=a.parse_args()
    main(opts.release,opts.names)
