# investigations/polycomb/code/worker_limit.py
"""Read the primary study's explicit release condition before changing Conway thread counts."""
from pathlib import Path
import csv,datetime,hashlib,json,os

R=Path(os.environ['RESEARCH']);PC=Path(os.environ['PC'])
F=R/'investigations/fragments/results'
W=Path(os.environ['WORK'])
STATUS=R/'logs/ac_resume_status.tsv'
def released():
    if not STATUS.exists():return None
    lines=STATUS.read_text().splitlines()
    if not lines or lines[-1].split('\t')[-1]!='0':return None
    with (F/'public_metadata.tsv').open() as h:
        a=[x for x in csv.DictReader(h,delimiter='\t') if x['xml_title'].startswith('H3K27ac_late_')]
    assert len(a)==10 and len(set(x['run_accession'] for x in a))==10
    verified=[]
    for x in a:
        k=x['run_accession']
        proof=F/(k+'_complete.json')
        if not proof.is_file() or not proof.stat().st_size:return None
        d=json.loads(proof.read_text())
        assert d['label']==x['public_name'] and d['accession']==k and d['autosomes']>0
        assert d['bytes']==(W/'retained/fragments'/(k+'.parquet')).stat().st_size
        verified.append(dict(run=k,label=d['label'],parquet_sha=d['sha256'],proof_sha=hashlib.sha256(proof.read_bytes()).hexdigest()))
    return dict(last=lines[-1],status_sha=hashlib.sha256(STATUS.read_bytes()).hexdigest(),complete=verified)

def limit():
    early=not (PC/'results/raw_me3_summary.tsv').exists()
    normal=not (PC/'results/parmar_complete.tsv').exists()
    prior=1 if (early or normal) else 3
    gate=released()
    if gate is None:return prior
    # The public me3 driver uses 3 threads. The normal reference uses one
    # while me3 is active, then 3. Leave 1 for single-core assessment.
    note=PC/'logs/ac_release.json'
    if not note.exists():
        gate['checked_at']=datetime.datetime.now(datetime.timezone.utc).isoformat()
        temp=note.with_suffix('.partial')
        temp.write_text(json.dumps(gate,indent=2))
        temp.replace(note)
    return 3 if (early and normal) else 4

if __name__=='__main__':print(limit())
