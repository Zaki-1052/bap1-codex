# synthesis/code/files.py
"""Validate all Phase 2 files, checksums and reader products from a local download."""
import csv
import importlib.util
import hashlib
from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('files_earlier',ROOT/'code/review/delivery.py')
old=importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)

def verify():
    groups=[ROOT/'investigations'/x for x in ['discordance','gene_contacts']]+list(ROOT.glob('reviews/synthesis_*'))
    groups+=[ROOT/'synthesis',ROOT/'setup/phase-2']
    files=sorted(p for base in groups for p in base.rglob('*') if p.is_file() or p.is_symlink())
    files+=[ROOT/k for k in ['README.md','Synthesis.pdf','Synthesis.html','SYNTHESIS.md','REPRODUCE.md',
            'STATUS.md','CONTINUATION.md','memory/MEMORY.md','memory/hypotheses.md','memory/delegates.md','literature/synthesis.md']]
    with ThreadPoolExecutor(max_workers=5) as pool:
        counts=Counter(pool.map(old.safe_check,files))
    print('Phase 2 file checks',len(files),counts)
    assert 'FAILED' not in counts
    pdf=[p for p in files if p.suffix=='.pdf']
    print('PDFs',len(pdf),'pages',sum(old.check_pdf(p) for p in pdf))
    for p in sorted((ROOT/'synthesis/data').glob('*.sha256')):
        rows=p.read_text().splitlines()
        for line in rows:
            code,f=line.split('  ',1)
            target=(ROOT/f).resolve()
            assert target.is_relative_to(ROOT)
            with target.open('rb') as s:
                assert hashlib.file_digest(s,'sha256').hexdigest()==code,(p,f)
        print('Hashes',p.name,len(rows))
    for k in ['inputs','retained_files']:
        with (ROOT/'manifests'/(k+'.tsv')).open() as file:
            t=list(csv.DictReader(file,delimiter='\t'))
        assert all(None not in row and None not in row.values() and '' not in row.values() for row in t)
        print(k,len(t),'records with complete fields')

if __name__=='__main__':
    verify()
