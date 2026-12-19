# reviews/final/source_integrity.py
"""Revisit original named laboratory inputs, including the reorganized Hi-C tree.

The comparison deliberately reports any departures. Artifacts will only
be used once the source of a departure has been examined. No substitution
of a file by name alone.
"""
import csv,hashlib,os,re,sys,datetime
from pathlib import Path
from collections import Counter

HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]
STAGE=Path(os.environ['WORK'])/'scratch/source_audit'
TRUSTED=[Path(s) for s in ['/data2/rs_256','/data/rs_256','/media/rs_256','/data2/codex/work',
        '/data2/codex/repos','/data2/codex/research','/home/ubuntu/cutruntools/assemblies']]
RELOCATED={'hic/cool/diffhic_troubleshoot/':'hic/cool/diffhic/diffhic_troubleshoot/',
           'hic/cool/megaenhancer_report/':'hic/cool/exploratory/megaenhancer_report/'}
SOURCE=[
'results/core/region_sources.tsv','results/core/cpg_sources.tsv','results/core/individual_tracks.tsv',
'results/core/wgbs_samples.tsv','investigations/contacts/results/input_index.tsv',
'investigations/rna/tables/core_input_checksums.tsv','investigations/noncg/results/deep_inputs.tsv',
'investigations/noncg/results/pilot_inputs.tsv','investigations/noncg/results/region_inputs.tsv',
'investigations/assay_qc/inputs.tsv','investigations/assay_qc/em_inputs.tsv',
'investigations/nuclear/results/panel_inputs.tsv','investigations/long_genes/results/junction_sources.tsv',
'investigations/polycomb/results/k36_input_files.tsv','investigations/polycomb/results/figure_s5_files.tsv',
'investigations/polycomb/results/source_files.tsv','investigations/polycomb/results/additional_inputs.tsv',
'investigations/polycomb/results/quant_regions_inputs.tsv','investigations/masking/results/reference_checks.tsv',
'investigations/fragments/results/ATAC_sources.tsv','investigations/fragments/results/H3K27ac_sources.tsv',
'investigations/variant/results/bam_metadata.tsv','investigations/long_genes/results/intron_bam.tsv']
COLS=['manifest','row','path','found','relocated','basis','expected','observed','size','mtime_ns','status']


def new_path(path):
    name=str(path)
    for key,value in RELOCATED.items():
        if key in name:return Path(name.replace(key,value))
    return path


def record():
    for name in SOURCE:
        with (BASE/name).open(newline='') as h:
            for i,row in enumerate(csv.DictReader(h,delimiter='\t'),2):
                k=next(f for f in ('path','path_under_repos','bam','source','file') if f in row)
                p=Path(row[k])
                if k=='path_under_repos':p=BASE.parent/'repos'/p
                assert p.is_absolute() and '..' not in p.parts and any(p.is_relative_to(t) for t in TRUSTED),str(p)
                assert not any(a in str(p) for a in ['bioinfo-resources','preflight','credentials'])
                q=new_path(p)
                assert any(q.resolve().is_relative_to(t.resolve()) for t in TRUSTED),str(q)
                point=dict(manifest=name,row=i,path=str(p),found=str(q),relocated=int(p!=q))
                if row.get('sha256') and row['sha256']!='NA':
                    expected=row['sha256']
                    assert re.fullmatch('[0-9a-f]{64}',expected), (name,i)
                    yield dict(**point,basis='sha256',expected=expected)
                else:
                    assert int(row['size'])>0 and int(row['mtime_ns'])>0
                    yield dict(**point,basis='size_mtime',expected=row['size']+' '+row['mtime_ns'])


def run(check_only=False):
    tasks=list(record())
    print('manifests',len(SOURCE),'rows',len(tasks),'files',len({t['path'] for t in tasks}),flush=True)
    if check_only:return
    STAGE.mkdir(parents=True,exist_ok=True)
    unique={t['found'] for t in tasks if t['basis']=='sha256'}
    vals={}
    for j,a in enumerate(sorted(unique,key=lambda x:(Path(x).stat().st_size if Path(x).is_file() else 0,x))):
        p=Path(a)
        if not p.is_file():continue
        first=p.stat()
        stamp=(first.st_size,first.st_mtime_ns,first.st_ino,first.st_ctime_ns)
        key=hashlib.sha256((a+str(stamp)).encode()).hexdigest()
        cache=STAGE/(key+'.sha256')
        if cache.exists():
            v=cache.read_text().strip()
            assert re.fullmatch('[0-9a-f]{64}',v)
        else:
            with p.open('rb') as src:v=hashlib.file_digest(src,'sha256').hexdigest()
            tmp=cache.with_suffix('.new')
            tmp.write_text(v+'\n')
            tmp.replace(cache)
        end=p.stat()
        assert (end.st_size,end.st_mtime_ns,end.st_ino,end.st_ctime_ns)==stamp
        vals[a]=(v,stamp)
        if j%50==0 or first.st_size>500000000:print('read',j+1,a,first.st_size,flush=True)
    for t in tasks:
        p=Path(t['found'])
        if not p.is_file():t['status']='missing';continue
        f=p.stat()
        t.update(size=f.st_size,mtime_ns=f.st_mtime_ns)
        if t['basis']=='sha256':
            obs,stamp=vals[t['found']]
            if stamp!=(f.st_size,f.st_mtime_ns,f.st_ino,f.st_ctime_ns):
                t.update(status='modified_during_run',observed=obs);continue
        else:obs=str(f.st_size)+' '+str(f.st_mtime_ns)
        t.update(observed=obs,status='match' if obs==t['expected'] else 'different')
    with (HERE/'source_integrity.tsv').open('w',newline='') as dst:
        w=csv.DictWriter(dst,fieldnames=COLS,delimiter='\t')
        w.writeheader()
        w.writerows(tasks)
    print('verified bytes',sum(v[1][0] for v in vals.values()),len(vals),'files')
    print(Counter((t['basis'],t['status'],t['relocated']) for t in tasks))
    for t in tasks:
        if t['status']!='match':print(t['status'],t['path'])
    print('Read the exception rows before inferring source stability.')
    if any(t['status'] in ['modified_during_run','missing'] for t in tasks):raise ValueError('Check paths or changing files')


if __name__=='__main__':run(sys.argv[1:]==['--list'])
