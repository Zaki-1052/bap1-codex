# synthesis/code/closure_versions.py
"""Check which shared Hi-C sources still match the provenance of the two December 20 snapshots."""
import csv
from datetime import datetime,timezone
from pathlib import Path
import hashlib

BASE=Path(__file__).resolve().parents[1]
def rows(name):
    with (BASE/name).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))

def main():
    reference={r['file']:r['live_digest'] for r in rows('data/hic_identity.tsv')}
    newer={r['source']:r['sha256'] for r in rows('hic/sources.tsv')}
    assert all(reference[k]==newer[k] for k in reference.keys()&newer.keys())
    more={**reference,**newer}
    out=BASE/'data/paper_last_check.tsv'
    assert not out.exists()
    differences=0
    with out.open('x') as stream:
        f=csv.writer(stream,delimiter='\t',lineterminator='\n')
        f.writerow(['source','previous','observed','matches','utc'])
        for name,digest in sorted(more.items()):
            assert name.startswith(('/data2/rs_256/','/data2/codex/','/data/rs_256/'))
            path=Path(name)
            if path.is_file():
                with path.open('rb') as h:
                    now=hashlib.file_digest(h,'sha256').hexdigest()
            else:
                now='absent'
            f.writerow([name,digest,now,digest==now,datetime.now(timezone.utc).isoformat()])
            if now!=digest:
                differences+=1
                print('changed after the previous snapshot',name,digest,now)
    print('Paths',len(reference),'+',len(newer),'unique',len(more),'additional changes',differences)
    if differences:
        raise ValueError('Review subsequent source changes')

if __name__=='__main__':
    main()
