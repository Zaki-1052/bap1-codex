# investigations/polycomb/code/ledger.py
"""Index recorded executions and, on request, checksum the retained products and current source."""
from collections import Counter
import csv
import hashlib
import os
from pathlib import Path
import re
import shlex
import argparse
from urllib.parse import unquote

ROOT=Path(os.environ['PC'])
WORK=Path(os.environ['PCWORK'])
LOG=ROOT/'logs'
RESULTS=ROOT/'results'
CODE=ROOT/'code'
LEDGER=RESULTS/'records'
LEDGER.mkdir(exist_ok=True)
EXACT=re.compile(r'^([0-9a-f]{64})  (.+)$')
TERMINAL=re.compile(r'^exit ([0-9]+) at (\S+)$')


def digest(f):
    with f.open('rb') as h:
        return hashlib.file_digest(h,'sha256').hexdigest()


def save(rows,file,columns=None):
    if not rows and not columns:
        raise ValueError(('No rows',file))
    cols=columns or list(rows[0].keys())
    assert all(list(r)==cols for r in rows)
    with (LEDGER/file).open('w') as stream:
        out=csv.DictWriter(stream,fieldnames=cols,delimiter='\t',lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


def read_rows(f):
    with f.open() as h:
        return list(csv.DictReader(h,delimiter='\t'))


def normalize_command(value):
    tokens=shlex.split(value)
    # Compare the analytical command, allowing scheduling priority to differ.
    if tokens[:2]==['nice','-n']:
        tokens=tokens[3:]
    mapping={'ASTRA_ROOT':os.environ['ASTRA_ROOT'],'MARINER':os.environ['MARINER'],
             'PC':str(ROOT),'PCWORK':str(WORK),'PY':os.environ['PY'],'TMPDIR':os.environ['TMPDIR']}
    for name,src in sorted(mapping.items(),key=lambda z:-len(z[1])):
        tokens=[t.replace(src,'$'+name) for t in tokens]
    return ' '.join(tokens)


def executions():
    rows=[];sources=[];protocol=[]
    for f in sorted(LOG.glob('*.log')):
        with f.open(errors='replace') as h:
            lines=h.read().splitlines()
        if len(lines)<3 or not lines[2].startswith('run ') or not lines[1].startswith('cwd '):
            continue
        stamp=lines[0]
        full=lines[2][4:].strip()
        analytical=normalize_command(full)
        signatures={}
        current={}
        for line in lines[3:]:
            match=EXACT.fullmatch(line)
            if not match:
                break
            checksum,path=match.groups()
            path=Path(path)
            if path.parent==CODE:
                signatures[path.name]=checksum
                if ('$PC/code/'+path.name) in analytical.split():
                    current[path.name]=checksum
        end=TERMINAL.fullmatch(lines[-1]) if lines else None
        state='without exit record' if not end else 'completed' if int(end[1])==0 else 'failed'
        code=int(end[1]) if end else ''
        endtime=end[2] if end else ''
        key=hashlib.sha256('\n'.join(f'{k} {v}' for k,v in sorted(signatures.items())).encode()).hexdigest()
        rows.append(dict(label=f.stem,started=stamp,ended=endtime,exit=code,state=state,
                         cwd=lines[1][4:],command=full,normalized=analytical,
                         n_script_checksums=len(signatures),script_set_sha=key,
                         relative_path=str(f.relative_to(ROOT))))
        for filename,sha in current.items():
            p=CODE/filename
            same=p.is_file() and digest(p)==sha
            sources.append(dict(label=f.stem,started=stamp,exit=code,program=filename,
                                script_sha=sha,agrees_with_current=same))
    rows.sort(key=lambda d:(d['started'],d['label']))
    save(rows,'executions.tsv')
    save(sources,'entry_scripts.tsv')
    counts=Counter(x['state'] for x in rows)
    print(len(rows),'executions',counts,'entry scripts with checksums',len(sources),flush=True)
    for f in sorted(LOG.glob('rebuild_plan_*.txt')):
        for line in f.read_text().splitlines():
            if not re.match(r'^check_[A-Za-z0-9_]+ ',line):
                continue
            label,cmd=line.split(' ',1)
            if not cmd:
                continue
            key=normalize_command(cmd)
            match=[q for q in rows if q['normalized']==key]
            successful=[q for q in match if q['state']=='completed']
            protocol.append(dict(proposal=f.name,step=label,normalized=key,observed=len(match),
                                 successful=len(successful),example=successful[-1]['label'] if successful else ''))
    if protocol:
        save(protocol,'rebuild_audit.tsv')
        print('plan commands requiring separate inspection')
        for row in protocol:
            if row['successful']==0:
                print(row['step'],row['normalized'][:125])
    return rows


def check_links():
    broken=[];total=0
    for f in sorted(ROOT.glob('*.md')):
        for n,line in enumerate(f.read_text().splitlines(),1):
            for entry in re.finditer(r'\]\(([^\s)]+)\)',line):
                path=entry[1]
                if re.match(r'^(?:https?://|mailto:|#)',path):
                    continue
                p=unquote(path.split('#',1)[0])
                total+=1
                full=(f.parent/p).resolve()
                if not full.exists():
                    broken.append(dict(document=f.name,line=n,path=p))
    save(broken,'unresolved_links.tsv',['document','line','path'])
    print('relative links checked',total,'unresolved',len(broken))
    for q in broken[:40]:
        print(q)
    return broken


def inventory(path,output,component):
    rows=[]
    for f in sorted(path.rglob('*')):
        if not f.is_file() or LEDGER in f.parents or '__pycache__' in f.parts:
            continue
        if f.is_symlink():
            raise ValueError(('Unexpected link in inventory',f))
        name=f.relative_to(path)
        first=name.parts[0]
        if component=='sync' and first in ['logs','preflight']:
            continue
        stat=f.stat()
        sha=digest(f)
        assert stat.st_size==f.stat().st_size and stat.st_mtime_ns==f.stat().st_mtime_ns
        rows.append(dict(tree=component,path=str(name),component=first if len(name.parts)>1 else 'top_level',
                         nbytes=stat.st_size,sha256=sha))
    save(rows,output)
    print(component,'recorded files',len(rows),'bytes',sum(q['nbytes'] for q in rows),flush=True)


def verify(path,table):
    rows=read_rows(LEDGER/table)
    assert len(rows)>0
    for q in rows:
        f=path/q['path']
        assert f.resolve().is_relative_to(path.resolve()) and f.stat().st_size==int(q['nbytes'])
        if digest(f)!=q['sha256']:
            raise ValueError(('Digest changed',q))
    print('verified',table,len(rows),flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('phase',choices=['preview','final','verify','sync','retained'])
    stage=a.parse_args().phase
    if stage in ['preview','final']:
        records=executions()
        missing=check_links()
        if stage=='final' and missing:
            raise RuntimeError('Resolve the missing document links first')
    if stage in ['final','sync']:
        inventory(ROOT,'sync.tsv','sync')
    if stage in ['final','retained']:
        inventory(WORK,'retained.tsv','retained')
    if stage=='verify':
        verify(ROOT,'sync.tsv')
        verify(WORK,'retained.tsv')
