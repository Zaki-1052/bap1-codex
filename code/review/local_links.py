# code/review/local_links.py
"""Audit relative Markdown links in the downloadable record, excluding archived source quotations."""
from pathlib import Path
import re
from urllib.parse import urlsplit,unquote
import argparse

BASE=Path(__file__).resolve().parents[2]
def scan(dirs):
    docs=0;links=0;bad=[]
    for root in dirs:
        p=BASE/root
        choices=[p] if p.is_file() else sorted(p.rglob('*.md'))
        if not choices:raise FileNotFoundError(p)
        for f in choices:
            parts=f.relative_to(BASE).parts
            if set(parts)&{'preflight','setup','.git','instructions','legacy'}:continue
            docs+=1
            base=f.parent
            if parts==('investigations','polycomb','earlier','before_reference_check','resume.md'):
                # Exact, hashed snapshot. Resolve its historical links relative
                # to the location where the original resume file was written.
                base=BASE/'investigations/polycomb'
                print('Archived file',f.relative_to(BASE),'checking at original location',base)
            inside=False
            for j,line in enumerate(f.read_text().splitlines(),1):
                if line.lstrip().startswith(('```','~~~')):
                    inside=not inside;continue
                if inside:continue
                for m in re.finditer(r'\[[^\]\n]+\]\(([^)\s]+)\)',line):
                    u=urlsplit(m.group(1))
                    if u.scheme or not u.path or u.netloc:continue
                    links+=1
                    dest=(base/unquote(u.path)).resolve()
                    if not dest.is_relative_to(BASE) or not dest.exists():
                        bad.append((str(f.relative_to(BASE)),j,m.group(1)))
    print('Markdown files',docs,'local links',links,'missing or out of tree',len(bad))
    for x in bad:print(*x)
    if bad:raise ValueError('Unresolved links')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folders',nargs='*',default=['.'])
    scan(p.parse_args().folders)
