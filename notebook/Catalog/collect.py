# research/notebook/Catalog/collect.py
"""Run at the vault root. Preview by default, --write for an empty collection, --verify to check it."""
from pathlib import Path
from collections import Counter, defaultdict
from urllib.parse import quote
from hashlib import sha256
import argparse, csv, re, io

parser=argparse.ArgumentParser(description=__doc__)
mode=parser.add_mutually_exclusive_group()
mode.add_argument('--write',action='store_true')
mode.add_argument('--verify',action='store_true')
args=parser.parse_args()
base=Path('research/notebook')
S,H,D='Sources/','History/','delete/'
goals=S+'01 - Goals and Context'
background=S+'02 - Background and Literature'
methods=S+'03 - Methods'
main=S+'04 - Findings and Synthesis'
process=H+'01 - Process and Planning'
early=H+'02 - Earlier Research'
memory=H+'03 - Research Memory'
skip=D+'Navigation and Logistics'
render='Reports and Readers/'
terms=dict(hic='Hi-C',rna='RNA',dna='DNA',gst='GST',em='EM',atac='ATAC',ub='Ub',bap1='BAP1',
           tet='TET',abc='ABC',pi='PI',nsd='NSD',dnmt='DNMT',evoc='evoC',noncg='Non-CG',k36='K36',
           readme='Overview',cf='CF',etv1='ETV1',brd4='BRD4',**{'hi-c-review':'Hi-C Review'})
def pretty(s):
    return ' '.join(terms.get(w.lower(),w.capitalize() if w.islower() or w.isupper() else w)
                    for w in re.split('[_ ]+',s) if w)

def classify(path):
    p=path.removeprefix('research/codex/')
    f=Path(p)
    name=f.name.lower()
    stem=f.stem.lower().removesuffix('.source')
    if '.pdf' in name and not name.endswith('.txt'):
        if name=='grant.pdf': return background
        if name in ('synthesis.pdf','review.pdf','hi-c-review.pdf'): return render+'PDF'
        if any(t in p for t in ('superseded','preaudit','halfpair')): return 'Figures/Superseded'
        return 'Figures/'+pretty(f.parts[1])
    if f.suffix in ('.html','.docx'): return render+('HTML' if f.suffix=='.html' else 'Word')
    if name.endswith('.md.source'): return early+'/Earlier methods'
    if name.endswith('.txt'):
        if p.startswith('research/paper/') and name.endswith(('readme.txt','methods_excerpt.txt','permutation_methods.md.txt')): return early+'/Hi-C'
        if name=='parmar_chromhmm_methods.txt': return methods
        if name=='prompt.txt' and '/reviews/' in p: return process+'/Reviewer prompts'
        if '/polycomb/earlier/' in p and len(f.parts)==5: return early+'/Polycomb'
        if '/audit_contacts/live/' in p and name.endswith('readme.md.txt'): return early+'/Hi-C'
        if '/synthesis/earlier/' in p: return early+'/Manuscripts'
        return D+'Other text and machine output'
    if 'transcript' in name or 'full-convo' in name or 'context-management-discussion' in name or name.endswith('-export.md'):
        return D+'Transcripts'
    if name in ('agents.md','claude.md','index.md','start.md','discussion-index.md'): return skip
    if p.startswith('discussion/'): return skip if stem=='readme' else main+'/Discussion'
    if p.startswith('astra-bap1/'):
        if len(f.parts)==2: return goals if stem in ('context','goal') else process
        if '/methods/' in p: return methods
        if '/research/' in p:
            if '/July-draft/' in p or stem in ('12-17-meeting','astra-goal'): return early+'/Lab notes and drafts'
            return background
        if '/project-memories/' in p: return memory+'/Prior projects'
        if '/preparation/' in p and stem in ('context','goal','research-agents'): return process+'/Preparation'
        if '/prompts/' in p and stem in ('astra-synthesis','fable-final','fable-review','progress-review','launch','local-discussion'): return process+'/Assignments'
        return skip
    if p.startswith('research/setup/'):
        return process+'/Snapshots' if stem in ('agents','goal','context','phase_2','setup','workspace','astra-synthesis','request','launch') else skip
    if len(f.parts)==2:
        if stem in ('findings','synthesis','fable_final','opus_report','readme'): return main
        if stem=='fable_review': return early+'/Reviews'
        if stem=='continuation': return memory+'/Handoffs'
        return process
    group=f.parts[1]
    if group=='memory':
        if stem=='pi_notes': return goals
        if stem=='fullpeaks': return methods
        return memory+('/Handoffs' if '/handoffs/' in p else '')
    if group=='literature': return background+'/Literature'
    if group=='manifests': return goals
    if group=='code': return methods
    if group=='synthesis':
        if 'earlier' in f.parts: return skip
        return process if p=='research/synthesis/README.md' else main
    if group=='paper': return early+'/Hi-C'
    if group in ('verification','logs'): return skip if stem=='atlas_transfer_note' else process+'/Reproduction'
    assert group in ('reviews','investigations'),p
    review=group=='reviews'
    if stem in ('commands','freeze','websearch','environment_notes') or '/inventory_raw/' in p: return skip
    old=(stem in """predictions handoff checkpoint questions reproduce reproduction index_updates index_proposal
         proposals record hypothesis progress recovery active_assignment finish closeout current resume live next
         workflow_notes provisional_etv1 register response initial scope proposed_hypothesis_updates audit_scope
         fable_review conway_record""".split() or stem.endswith('plan')
         or any(x in f.parts for x in ['earlier','before','historical','logs','superseded'])
         or any(t in p for t in ('nanopore/history','nanopore/orientation','discordance/comparisons','direction/external_check','evoc_strands/extract')))
    if p in ('research/reviews/FABLE_FINAL.md','research/reviews/opus_audit/SUMMARY.md','research/reviews/final/README.md'): return main
    section='06 - Reviews' if review else '05 - Investigations'
    if review and '/opus_audit/' in p and not old: section='07 - Detailed Opus Audit'
    return (H if old else S)+section+'/'+pretty(f.parts[2] if len(f.parts)>3 else 'general')

def title(path):
    special={
        'astra-bap1/astra-sources/research/bap1-paper.md':'BAP1 Paper',
        'astra-bap1/astra-sources/research/grant.pdf':'Ferguson Lab Grant',
        'research/setup/SETUP.source.md':'Earlier Astra Setup',
        'research/setup/WORKSPACE.source.md':'Earlier Astra Workspace',
        'research/reviews/final/README.md':'Final Correction Register',
        'research/reviews/opus_audit/SUMMARY.md':'Opus Closing Audit Summary',
        'research/Review.pdf':'Review Brief',
        'research/Synthesis.pdf':'Synthesis Brief',
        'research/Review.html':'Review Reader',
        'research/Synthesis.html':'Synthesis Reader',
        'research/synthesis/genes.html':'Gene Browser',
    }
    if path in special: return special[path]
    parts=list(Path(path.removeprefix('research/codex/')).parts)
    name=re.sub(r'\.(md|pdf|txt|docx|html)(\.(preaudit|halfpair|source))?$','',parts.pop())
    name=name.removesuffix('.md').removesuffix('.source')
    if parts[:2] in (['research','reviews'],['research','investigations']):
        parts=['Review' if parts[1]=='reviews' else 'Study']+parts[2:]
    elif parts[:2]==['astra-bap1','astra-sources']: parts=parts[2:]
    elif parts[:1]==['research'] and len(parts)>1: parts=parts[1:]
    if parts==['research'] and name!='README': parts=[]
    if parts==['astra-bap1']: parts=['Astra']
    if name=='README' and parts==['research']: return 'BAP1 Research Overview'
    return ' - '.join(pretty(v) for v in parts+[name])

def split(data):
    lines=data.splitlines(keepends=True)
    totals=[0]
    cuts={}
    fence=None
    for i,line in enumerate(lines):
        s=line.strip()
        if not fence and i:
            if re.match(rb'^#{1,6}\s',line): cuts[i]=0
            elif not lines[i-1].strip() and s and not s.startswith((b'|',b'\x60\x60\x60')): cuts[i]=1400
        if fence:
            if s.startswith(fence) and not s.strip(fence[:1]): fence=None
        elif s.startswith((b'~~~',b'\x60\x60\x60')): fence=s[:3]
        totals.append(totals[-1]+len(line.split()))
    n=totals[-1]
    starts=[0]
    # Keep the 6,617-word Opus register together. Its findings form one table.
    if n>6800:
        for left in range(round(n/4200),1,-1):
            prev=totals[starts[-1]]
            goal=prev+(n-prev)/left
            choices=[i for i in cuts if 1900<=totals[i]-prev<=5700 and n-totals[i]>=1800*(left-1)]
            assert choices,n
            starts.append(min(choices,key=lambda i:abs(totals[i]-goal)+cuts[i]))
    return [(i+1,j,b''.join(lines[i:j])) for i,j in zip(starts,starts[1:]+[len(lines)])]

generated = {base, Path('research/NotebookLM Final'), Path('research/NotebookLM Cleanup')}
paths=sorted((p for p in Path('.').rglob('*') if generated.isdisjoint(p.parents) and '.git' not in p.parts
              and re.search(r'\.(md|txt|html|docx|pdf|md\.source|pdf\.preaudit|pdf\.halfpair)$',p.name,re.I)
              and not p.is_symlink() and p.is_file()),key=lambda p:(str(p).startswith('research/codex/'),str(p).startswith('research/setup/'),len(p.parts),str(p)))
def priority(path):
    return ['Sources','History','Reports and Readers','Figures','delete'].index(classify(str(path)).split('/')[0])
seen={}
used=set()
rows=[]
files={}
stats=Counter()
words=Counter()
index=defaultdict(list)
def add(dest,data):
    assert dest not in files,dest
    files[dest]=data

for src in sorted(paths,key=priority):
    path=str(src)
    data=src.read_bytes()
    sha=sha256(data).hexdigest()
    folder=classify(path)
    canonical=seen.setdefault(sha,path)
    if path!=canonical: folder=D+'Duplicates'
    text=src.suffix in ('.md','.txt','.source')
    wc=len(data.split()) if text else 0
    if folder.startswith(D):
        dest=folder+'/'+path+'.copy'
        # Preserve historical exclusion paths in Inventory.tsv without making spare copies.
        rows.append([path,sha,wc,folder,canonical,dest,'',''])
        continue
    label=title(path)
    ext='.md' if text else '.pdf' if '.pdf' in src.name else src.suffix
    if label.casefold() in used: label+=' - '+ext[1:].upper()
    if label.casefold() in used: label+=' - '+sha[:7]
    used.add(label.casefold())
    parts=split(data) if text else [('','',data)]
    assert b''.join(t[2] for t in parts)==data
    if len(parts)>1:
        folder+='/'+label
        print(label,[len(t[2].split()) for t in parts], [t[2][:32].decode(errors='ignore') for t in parts[1:]])
    for number,(start,end,chunk) in enumerate(parts,1):
        name=label+(f' - Part {number:02}' if len(parts)>1 else '')
        dest=folder+'/'+name+ext
        add(dest,chunk)
        rows.append([path,sha,wc,folder,canonical,dest,start,end])
        key='/'.join(folder.split('/')[:2])
        stats[key]+=1
        words[key]+=len(chunk.split()) if text else 0
        index[folder].append((name,dest))
        if text: chunk.decode('utf-8')
        if ext=='.pdf': assert chunk.startswith(b'%PDF'),dest
        if text and folder.startswith(S) and len(chunk.split())<100: print('Short',path)
for k in sorted(stats): print(k,stats[k],words[k])
print('Inputs',len(paths),'Unique',len(seen),'Retained files',len(files))
print('Total words',sum(words.values()),'Sources',sum(v for k,v in words.items() if k.startswith(S)))
print(Counter(r[3] for r in rows if r[3].startswith(D)))

def link(label,path):
    return f'[{label}]({quote(str(path))})'

pages=defaultdict(list)
for folder,items in sorted(index.items()):
    key='/'.join(folder.split('/')[:2])
    lines=pages[key]
    if folder!=key: lines.extend(['','## '+folder[len(key)+1:],''])
    for name,dest in sorted(items):
        heading=''
        if ' - Part ' in name:
            heading=next((x.strip('# ') for x in files[dest].decode().splitlines() if x.startswith('#')), '')
        lines.append('- '+link(name,'../'+dest)+(' · '+heading if heading else ''))
contents=['# BAP1 source index','','[Reading guide](../README.md) · [Original paths and line ranges](Inventory.tsv)','']
for group in ('Sources','History','Reports and Readers','Figures'):
    contents.extend(['## '+group,''])
    for key in sorted(pages):
        if not key.startswith(group+'/'): continue
        label=key.split('/')[1]
        filename=group+' - '+label+'.md'
        page=['# '+label,'','[All collections](Source%20Index.md)','']+pages[key]
        add('Catalog/'+filename,('\n'.join(page)+'\n').encode())
        count=('1 file' if stats[key]==1 else f'{stats[key]} files')+(f' · {words[key]:,} words' if words[key] else '')
        contents.append('- '+link(label,filename)+' · '+count)
    contents.append('')
add('Catalog/Source Index.md','\n'.join(contents).encode())
table=io.StringIO()
writer=csv.writer(table,delimiter='\t',lineterminator='\n')
writer.writerow(['original','sha256','original_text_words','collection','canonical_original','copy','first_line','last_line'])
writer.writerows(sorted(rows,key=lambda r:(r[0],r[5])))
add('Catalog/Inventory.tsv',table.getvalue().encode())
assert len({d.casefold() for d in files})==len(files)
assert {r[0] for r in rows}==set(map(str,paths))
if args.write:
    for dest in files:
        if (base/dest).exists(): raise FileExistsError(dest)
    for dest,data in files.items():
        target=base/dest
        target.parent.mkdir(exist_ok=True,parents=True)
        with target.open('xb') as output: output.write(data)
if args.verify or args.write:
    for dest,data in files.items():
        assert (base/dest).read_bytes()==data,dest
    reconstructed=defaultdict(list)
    for row in rows:
        if row[3].startswith(D): continue
        reconstructed[row[0]].append(base/row[5])
    for path,parts in reconstructed.items():
        assert b''.join(part.read_bytes() for part in sorted(parts))==Path(path).read_bytes(),path
    for group in ('Sources','History','Figures','Reports and Readers'):
        actual={str(p.relative_to(base)) for p in (base/group).rglob('*') if p.is_file() and p.name!='.DS_Store'}
        assert actual=={d for d in files if d.startswith(group+'/')},group
    from urllib.parse import unquote
    links=0
    for page in [base/'README.md',*(base/'Catalog').glob('*.md')]:
        for href in re.findall(r'^.*?\]\(([^)]+)\)',page.read_text(),re.M):
            target=page.parent/unquote(href.split('#')[0])
            assert target.is_file(),target
            links+=1
    print('Checked',links,'link targets.')
    print('Verified the inventory and every retained document byte for byte, including',sum(len(v)>1 for v in reconstructed.values()),'split documents.')
