# reviews/final/panel_paths.py
"""Reproduce the saved nuclear panels from the moved source into private scratch."""
from common import *
import sys,shutil,gzip
from pathlib import Path

sys.path.insert(0,str(R/'investigations/nuclear'))
import panels


def run():
    target=W/'scratch/source_audit/verify_panels'
    target.mkdir(parents=True,exist_ok=True)
    old=panels.TAB
    for name in ['nature_files.tsv','supplements_files.tsv']:shutil.copyfile(old/name,target/name)
    print(panels.__file__,hash_file(Path(panels.__file__)))
    panels.TAB=target
    panels.main()
    names=['perturbed_transcripts.tsv.gz','long_transcripts.tsv.gz','panel_overlap.tsv']
    for label in ['enh','gene','ac','etv_ac','hgd','lab']:
        names.extend([label+'_loci.tsv.gz',label+'_merged.tsv'])
    results=[]
    for name in names:
        def checksum(folder):
            reader=gzip.open if name.endswith('.gz') else open
            with reader(folder/name,'rb') as h:return hashlib.sha256(h.read()).hexdigest()
        rec=dict(file=name,original=checksum(old),recomputed=checksum(target))
        assert rec['original']==rec['recomputed'],name
        results.append(rec)
    for folder in [old,target]:
        assert sorted(read(folder/'panel_inputs.tsv').sha256)==sorted(read(old/'panel_inputs.tsv').sha256)
    write(pd.DataFrame(results),Path(__file__).resolve().parent/'panel_checks.tsv')
    print('verified',len(results),'uncompressed outputs, all five input file hashes match')


if __name__=='__main__':run()
