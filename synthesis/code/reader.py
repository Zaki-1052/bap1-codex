# synthesis/code/reader.py
"""Assemble local Markdown, preserving the older reports as independently labeled records."""
from collections import Counter
import csv
import hashlib
import html
import importlib.util
import os
from pathlib import Path
import re
import sys
from urllib.parse import quote,unquote,urlsplit

ROOT=Path(__file__).resolve().parents[2]
HERE=ROOT/'synthesis'
OUT=ROOT/'Synthesis.html'
ORIGINAL=ROOT/'code/review/reader.py'
spec=importlib.util.spec_from_file_location('old_reader',ORIGINAL)
old=importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
ESC=html.escape

FEATURES={
  'SYNTHESIS.md':'Where active genes lose 5hmCG',
  'investigations/gene_contacts/scale.md':'Between genes and within them',
  'investigations/discordance/chemistry.md':'Two chemical forms in the same gene',
  'investigations/gene_contacts/README.md':'Gene identity and contact partners',
  'investigations/discordance/README.md':'Where the histone changes disagree',
  'investigations/discordance/cores.md':'The exception at the center',
  'reviews/synthesis_contacts/README.md':'Distant Polycomb contacts',
  'synthesis/papers.md':'Decisions for the manuscripts',
  'synthesis/README.md':'Figures and verification'}
GUIDES={
  'investigations/gene_contacts/chemistry_check.md':'Matched CpGs in three DNA assays',
  'investigations/gene_contacts/activity.md':'Normal activity and DNA',
  'investigations/discordance/context.md':'Do the sites gain Polycomb?',
  'investigations/discordance/regional.md':'Regional chromatin and DNA',
  'investigations/discordance/precision.md':'Activity and measurement error',
  'reviews/synthesis_maturation/README.md':'Testing developmental delay',
  'reviews/synthesis_activity/README.md':'Where acetylation contrasts grow',
  'reviews/synthesis_mechanism/README.md':'Testing DNMT3A1 recruitment',
  'reviews/synthesis_contacts/versions.md':'Hi-C changes through the first review',
  'synthesis/hic/README.md':'Figure 2E and the later analysis',
  'literature/synthesis.md':'Papers that affect the interpretation',
  'investigations/cohorts/README.md':'Cohorts and overlap',
  'manifests/grant_scope.md':'Which other assays were available?',
  'memory/hypotheses.md':'Full register of hypotheses',
  'memory/delegates.md':'New and previous reviewers',
  'REPRODUCE.md':'From earlier inputs to Phase 2',
  'synthesis/earlier/README.md':'Historical source tables'}
OLDER={
 'FINDINGS.md':'First Astra report',
 'reviews/final/README.md':'First Astra audit',
 'OPUS_REPORT.md':'Opus 5.5 report',
 'reviews/opus_audit/SUMMARY.md':'Opus closing audit',
 'reviews/FABLE_REVIEW.md':'Fable’s standalone review',
 'memory/pi_notes.md':'Cole’s comments on the assays',
 'reviews/opus_fable/README.md':'Fable’s advice during the Opus work'}
SKIP={'register','handoff'}
GROUPS={'gene_contacts':'Genes and contacts','discordance':'Regulatory DNA',
        'synthesis_critique':'First restricted opinion','synthesis_final_critique':'Second restricted opinion',
        'synthesis_reading':'Draft review','synthesis_scale_check':'Scale check',
        'synthesis_contacts':'Hi-C','synthesis_gene_check':'Gene check','synthesis_maturation':'Maturation',
        'synthesis_mechanism':'Mechanism','synthesis_activity':'Acetylation',
        'synthesis_partner_check':'Hi-C partner check','synthesis_region_check':'Regional check',
        'synthesis_recount':'DNA recount'}
SOURCE_COPIES={}
with (HERE/'earlier/locations.tsv').open() as docs:
    for r in csv.DictReader(docs,delimiter='\t'):
        p=ROOT/r['reader_copy']
        assert hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256']
        SOURCE_COPIES[os.path.normpath(ROOT.parent/r['original_path'])]=p
PHASE1=(ROOT/'Review.html').read_text()
ARCHIVE=set(re.findall(r'<template id="page-([^"]+)"',PHASE1))
assert len(ARCHIVE)>250

def order():
    q={p:('Phase 2',v) for p,v in FEATURES.items()}
    q.update({p:('Evidence',v) for p,v in GUIDES.items()})
    q.update({p:('Earlier record',v) for p,v in OLDER.items()})
    for pat in ('investigations/gene_contacts/*.md','investigations/discordance/*.md','reviews/synthesis*/*.md'):
        for f in sorted(ROOT.glob(pat)):
            if f.stem in SKIP:continue
            tag=f.relative_to(ROOT).as_posix()
            label=GROUPS[f.parent.name]
            q.setdefault(tag,(label,None))
    return q

def key_for(name):
    return name.removesuffix('.md').removesuffix('/README').replace('/','-').lower()

def link(current,dest,img,pages,log):
    u=urlsplit(dest)
    if u.scheme:
        assert u.scheme in {'https','http','mailto'} and not img
        log['web']+=1
        return dest
    assert not u.netloc
    original=ROOT/current
    path=Path(os.path.normpath(original.parent/unquote(u.path))) if u.path else original
    if str(path) in SOURCE_COPIES:
        path=SOURCE_COPIES[str(path)]
        log['archived source']+=1
    assert path.is_relative_to(ROOT),(current,dest)
    k=path.relative_to(ROOT).as_posix()
    if k=='opus-transcript.md':
        assert current in OLDER
        log['transcript archive note']+=1
        return '#synthesis-earlier'
    if k=='Synthesis.html':
        log['front']+=1
        return '#synthesis'
    assert path.exists() and not path.is_symlink(),(current,dest)
    if path.is_dir() and (path/'README.md').is_file():
        k+='/README.md'
    sec=unquote(u.fragment)
    if k in pages:
        part=pages[k]
        if sec and sec not in part['headings']:
            print('MISSING ANCHOR',current,dest)
            log['bad']+=1
        log['reader']+=1
        return '#'+part['name']+('/'+quote(sec,safe='._-') if sec else '')
    if k.endswith('.md') and key_for(k) in ARCHIVE and k not in ['README.md','memory/communications.md']:
        anchor=key_for(k)
        if sec:
            section=PHASE1.split('<template id="page-'+anchor+'"',1)[1].split('</template>',1)[0]
            if 'id="'+ESC(sec)+'"' not in section:
                print('MISSING ARCHIVE ANCHOR',current,dest)
                log['bad']+=1
            anchor+='/'+quote(sec,safe='._-')
        log['phase 1']+=1
        return 'Review.html#'+anchor
    if k.endswith('.md') and sec and sec not in old.parse(k)['headings']:
        print('MISSING RAW ANCHOR',current,dest)
        log['bad']+=1
    log['image' if img else 'file']+=1
    return quote(k,safe='/._-')+('#'+u.fragment if u.fragment else '')

def article(row,pages,log):
    raw=row['raw']
    for token in row['tokens']:
        for t in token.children or []:
            if t.type not in ('image','link_open'):continue
            img=t.type=='image'
            attr='src' if img else 'href'
            dest=link(raw,t.attrGet(attr),img,pages,log)
            t.attrSet(attr,dest)
            if img:
                old.set_image_size(t,dest)
            elif not dest.startswith('#'):
                t.attrSet('rel','noopener noreferrer')
                t.attrSet('target','_blank')
    body=old.M.renderer.render(row['tokens'],old.M.options,{})
    assert '<script' not in body and '<style' not in body
    body=body.replace('<table>','<div class="wide" tabindex="0"><table>').replace('</table>','</table></div>')
    if raw=='SYNTHESIS.md':
        body=body.replace('<a href="#synthesis">Offline reader</a> · ','')
    if raw in OLDER:
        extra=' This opinion predates the new tests. Its transcript link opens a provenance note.' if raw=='reviews/FABLE_REVIEW.md' else ''
        body=('<div class="historical"><b>Earlier record.</b> Later tests and current versions are described in the '
              '<a href="#synthesis">Phase 2 account</a> and <a href="#synthesis-papers">manuscript decisions</a>.'+extra+'</div>'+body)
    if raw=='reviews/synthesis_contacts/versions.md':
        body='<div class="historical">The <a href="#synthesis-hic">subsequent Figure 2E replacement</a> supersedes the paragraph about its earlier spatial test.</div>'+body
    if raw.endswith('response.md'):
        body='<div class="historical">Restricted opinion from Opus 4.8. See the assessment in this review for corrections and subsequent evidence.</div>'+body
    return body

def main():
    print('Renderer',sys.version,old.markdown_it.__version__)
    register=order()
    pages={p:old.parse(p) for p in register}
    pages['synthesis/README.md']['name']='synthesis-guide'
    assert len(pages)==len({p['name'] for p in pages.values()})
    stats=Counter()
    menu=[];views=[];manifest=[]
    for p,(cat,alias) in register.items():
        entry=pages[p]
        name=entry['name']
        title=alias or entry['title']
        if p.endswith('/response.md'):
            title='Critic’s response'
        src='<a class="path" target="_blank" rel="noopener noreferrer" href="'+quote(p)+'">'+ESC(p)+'</a>'
        print('Rendering',p,flush=True)
        body=article(entry,pages,stats)
        menu.append(f'<a href="#{name}" class="choice" data-key="{name}"><small>{ESC(cat)}</small>{ESC(title)}</a>')
        views.append(f'<template id="page-{name}" data-title="{ESC(title)}">{src}{body}</template>')
        manifest.append([name,p,hashlib.sha256((ROOT/p).read_bytes()).hexdigest(),cat,title])
    print('Count',len(pages),'links',stats)
    if stats['bad']:
        raise ValueError('Check heading references')
    with (HERE/'data/reader.tsv').open('w') as f:
        v=csv.writer(f,delimiter='\t',lineterminator='\n')
        v.writerow(['id','source','sha256','group','title'])
        v.writerows(manifest)
    frame=(HERE/'code/reader.html.in').read_text()
    output=(frame.replace('@@N@@',str(len(pages))).replace('@@CHOICES@@','\n'.join(menu))
            .replace('@@PAGES@@','\n'.join(views)))
    assert '@@N@@' not in output
    OUT.write_text(output)
    print(OUT.name,OUT.stat().st_size,hashlib.sha256(OUT.read_bytes()).hexdigest())

if __name__=='__main__':
    main()
