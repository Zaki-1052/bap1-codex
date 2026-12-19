# investigations/polycomb/code/keep_laas_ac.py
"""Keep four unmodified public ChIP and input BigWigs for the primary investigator."""
import csv,json,hashlib,os,shutil,subprocess
from pathlib import Path
import pyBigWig,requests

PUBLIC=Path(os.environ['PCWORK'])/'laas_bw'
PUBLIC.mkdir(exist_ok=True)
TABLE=Path(os.environ['PC'])/'results'
SCR=Path(os.environ['TMPDIR'])
LAB=Path(os.environ['WORK'])/'reference_data/mm10.fa.fai'
sizes={q.split()[0]:int(q.split()[1]) for q in LAB.read_text().splitlines()}
with (TABLE/'laas_manifest.tsv').open() as inp:
    selected=[r for r in csv.DictReader(inp,delimiter='\t') if r['mark']=='H3K27ac']
assert len(selected)==4
rows=[]
for r in selected:
    assert shutil.disk_usage(PUBLIC).free>68*1024**3
    url=r['url']
    name=r['gsm']+'.bw'
    final=PUBLIC/name
    with requests.head(url,allow_redirects=True,timeout=30) as res:
        res.raise_for_status()
        n=int(res.headers['Content-Length'])
    tmp=final.with_suffix('.partial')
    if not final.is_file():
        cmd=['curl','--silent','--show-error','--fail','--location','--connect-timeout','20','--retry','3',
             '--max-time','360','--continue-at','-','--output',str(tmp),url]
        print(*cmd,flush=True)
        subprocess.run(cmd,check=True)
        assert tmp.stat().st_size==n
        tmp.replace(final)
    assert final.stat().st_size==n
    with final.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
    with pyBigWig.open(str(final)) as f:
        assert f.header()['nBasesCovered']>0
        assert all(f.chroms(c)==sizes[c] for c in [f'chr{i}' for i in range(1,20)])
    # A complete hard link is optional prefetch for the separate running tile calculation.
    # Its unlink after successful tiling does not affect this retained copy.
    lock=SCR/name
    check=PUBLIC.parent/'matlik'/(r['gsm']+'.json')
    if check.is_file():
        assert json.loads(check.read_text())['source_sha']==sha
    elif not lock.exists():
        try:os.link(final,lock)
        except FileExistsError:print('tile worker already opened its own file')
    print(name,n,sha,flush=True)
    rows.append(dict(**r,path=str(final),sha256=sha,bytes=n))
with (TABLE/'laas_original_files.tsv').open('w') as out:
    w=csv.DictWriter(out,fieldnames=list(rows[0]),delimiter='\t')
    w.writeheader()
    w.writerows(rows)
