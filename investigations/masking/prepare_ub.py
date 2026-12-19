# investigations/masking/prepare_ub.py
"""Verify archived outputs or stage the same input once for the two references.

The original run used per-library jobs. This serial entry point reuses exactly
the same acquisition, alignment and validation functions. It does not change
the count model or repeated analysis steps. Use a fresh output copy for work.
"""
from pathlib import Path
import sys,subprocess,json,argparse
# Load our file before remap adds the sibling fragments folder, which
# also contains a file named contrasts.py. Verify its location directly.
import contrasts
assert Path(contrasts.__file__).resolve()==Path(__file__).resolve().with_name('contrasts.py')
from contrasts import GROUPS
import share_trim
from remap import align, read, META, RECORD, ARCHIVE, ORIGINAL, TARGET, hash_file, TEMP


def receipt(row,folder,products):
    tag=row.run_accession
    qc=json.loads((folder/(tag+'_trim.json')).read_text())
    p=json.loads((folder/(tag+'_complete.json')).read_text())
    f=products/(tag+'.parquet')
    assert qc['run']==tag and p['accession']==tag and p['label']==row.public_name
    assert row.spots==qc['total_pairs']==p['raw_pairs']
    assert p['all_pairs']==qc['filtered_pairs']==sum(c['all_pairs'] for c in p['chunks'])
    assert qc['pairs']==[x['chunk'] for x in p['chunks']]
    assert p['autosomes']==align.pq.ParquetFile(f).metadata.num_rows
    assert p['sha256']==hash_file(f) and p['bytes']==f.stat().st_size
    print(tag,row.public_name,p['source'],p['raw_pairs'],p['all_pairs'],p['sha256'],flush=True)
    return qc


def build(row,paired,threads):
    name=row.run_accession
    lab_done=(RECORD/(name+'_complete.json')).is_file()
    full_done=(ARCHIVE/(name+'_complete.json')).is_file()
    # The lab and full readers have isolated output paths. Stage the mates
    # before the laboratory collector removes its own temporary directory links.
    if not lab_done:
        align.free()
        folder=align.resolve(name)
        assert folder.resolve()==folder
        align.trim(row,folder,threads)
        if paired and not full_done:
            ARCHIVE.mkdir(exist_ok=True,parents=True)
            TEMP.mkdir(exist_ok=True,parents=True)
            share_trim.prepare(name)
        align.collect(row,threads)
    if paired and (not full_done or not (ARCHIVE/(name+'_mates.json')).exists()):
        if not (ARCHIVE/(name+'_trim.json')).is_file():
            raise RuntimeError('Original lab output without paired staging. Supply a new acquisition in fresh roots.')
        subprocess.run([sys.executable,'-u',str(Path(__file__).with_name('remap_shared.py')),
                        'H2AK119ub_late','--threads',str(threads),'--accessions',name],check=True)


def run():
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['verify','build'])
    p.add_argument('--threads',type=int,default=5,choices=range(4,9))
    args=p.parse_args()
    data=read(META).set_index('run_accession',drop=False)
    ref=data[data.xml_title.str.startswith('H2AK119ub_late_')]
    assert len(ref)==12 and ref.index.is_unique
    assert set(ref.index)=={f'SRR371015{i}' for i in GROUPS['ub_6']}
    if args.mode=='build':
        # Fresh outputs live in the designated private workspace.
        assert ORIGINAL==align.RET and align.DATA==RECORD
        assert (ORIGINAL/'pairs').is_file()
    for row in ref.itertuples(index=False):
        name=row.run_accession
        paired=int(name[-2:]) in GROUPS['ub_3']
        if args.mode=='build':build(row,paired,args.threads)
        orig=receipt(row,RECORD,ORIGINAL)
        if paired:
            second=receipt(row,ARCHIVE,TARGET)
            for k in ['summary','hashes','filtering','route','filtered_pairs']:
                assert orig[k]==second[k]
            result=json.loads((ARCHIVE/(name+'_mates.json')).read_text())
            assert result['perfect_filtered_match'] and result['n_trim_equal']==result['n_trim']==len(orig['hashes'])
    print('Verified all 12 laboratory and 6 paired full-reference H2AK119ub libraries')


if __name__=='__main__':run()
