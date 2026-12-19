# investigations/polycomb/code/record_check.py
"""Audit local document targets, reproducibility of commands and available source revisions."""
from collections import defaultdict
from pathlib import Path
import re
import shlex
from urllib.parse import unquote

from ledger import CODE,ROOT,LOG,EXACT,TERMINAL,digest,save


def slug(name):
    # Conservative GitHub-style routing for these plain Markdown headings.
    # Unrecognized headings require inspection, never automatic replacement.
    visible=re.sub(r'\[([^\]]*)\]\([^)]*\)',r'\1',name)
    plain=re.sub(r'<[^>]+>','',visible).lower().strip()
    return re.sub(r'[^\w \-]','',plain).replace(' ','-')


def document(file):
    active=True
    for i,line in enumerate(file.read_text().splitlines(),1):
        if line.lstrip().startswith('```'):
            active=not active
            continue
        if active:
            yield i,line
    if not active:
        raise ValueError(('Unclosed code block',file))


def links():
    docs=[f for f in ROOT.rglob('*.md') if 'earlier' not in f.relative_to(ROOT).parts]
    headings={}
    for f in docs:
        tags=set()
        for _,line in document(f):
            title=re.match(r'^#{1,6}\s+(.+?)\s*$',line)
            if title:
                first=slug(title[1])
                value=first
                i=0
                while value in tags:
                    i+=1; value=f'{first}-{i}'
                tags.add(value)
        headings[f.resolve()]=tags
    found=[];issues=[]
    external=defaultdict(list)
    for f in docs:
        for line_index,line in document(f):
            for link in re.finditer(r'\]\(([^\s)]+)\)',line):
                ref=link[1]
                if ref.startswith(('https://','http://')):
                    external[ref].append(str(f.relative_to(ROOT)))
                    continue
                name,_,anchor=unquote(ref).partition('#')
                target=(f.parent/name).resolve() if name else f.resolve()
                key=dict(document=str(f.relative_to(ROOT)),line=line_index,target=ref)
                code='path'
                if not target.exists():
                    code='missing'
                elif anchor and target in headings:
                    code='anchor' if anchor in headings[target] else 'unconfirmed_heading'
                elif anchor:
                    code='other_document'
                row=dict(**key,check=code)
                if code in ['missing','unconfirmed_heading']:
                    issues.append(row)
                found.append(row)
    save(found,'document_links.tsv')
    save(issues,'links_for_review.tsv',['document','line','target','check'])
    print('Documents',len(docs),'relative links',len(found),
          'heading and path issues',len(issues),'external URL strings',len(external))
    for item in issues[:40]:
        print(item)
    return issues


def revisions():
    # Compare direct program names against the actual hashes in each log.
    copies=defaultdict(list)
    for base in [CODE,ROOT/'earlier']:
        for f in sorted(base.rglob('*')):
            if f.is_file() and '__pycache__' not in f.parts:
                copies[digest(f)].append(str(f.relative_to(ROOT)))
    tally=defaultdict(list)
    core=defaultdict(set)
    for f in sorted(LOG.glob('*.log')):
        body=f.read_text(errors='replace').splitlines()
        if len(body)<4 or not body[2].startswith('run ') or not body[1].startswith('cwd '):
            continue
        entry=shlex.split(body[2][4:])
        end=TERMINAL.fullmatch(body[-1])
        state='interrupted' if not end else 'failed' if end[1]!='0' else 'completed'
        for row in body[3:]:
            m=EXACT.fullmatch(row)
            if not m:
                break
            sha,path=m.groups()
            if '/code/core/' in path:
                core[Path(path).name].add(sha)
            elif path in entry:
                tally[Path(path).name,sha,state].append(f.name)
    records=[];missing=[]
    for (name,sha,exit_class),versions in sorted(tally.items()):
        paths=copies[sha]
        item=dict(program=name,sha=sha,state=exit_class,invocations=len(versions),
            first_example=versions[0],available='|'.join(paths),current='code/'+name in paths)
        records.append(item)
        if not paths:
            missing.append(item)
    save(records,'source_revisions.tsv')
    save(missing,'source_revisions_unavailable.tsv',list(records[0]))
    shared=[]
    for name,values in sorted(core.items()):
        actual=digest(ROOT.parents[1]/'code'/'core'/name)
        for sha in values:
            shared.append(dict(name=name,observed_sha=sha,current_sha=actual,agrees=sha==actual))
    save(shared,'common_sources.tsv')
    print('Direct program records',len(records),'without exact copy',len(missing),'core source versions',len(shared))
    for row in missing:
        print(row['program'],row['state'],row['invocations'],row['first_example'])
    for row in shared:
        if not row['agrees']:
            print(row)


if __name__=='__main__':
    links()
    revisions()
