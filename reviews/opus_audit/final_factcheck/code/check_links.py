# research/reviews/opus_audit/final_factcheck/code/check_links.py
# Checks every relative Markdown link (and .md anchors) from each file's own directory.
import re,os,sys
for f in sys.argv[1:]:
    d=os.path.dirname(os.path.abspath(f))
    txt=open(f).read()
    links=re.findall(r'\]\(([^)]+)\)',txt)
    n=0;bad=[]
    for l in links:
        if l.startswith('http'): continue
        n+=1
        p=l.split('#')[0]
        anchor=l.split('#')[1] if '#' in l else None
        full=os.path.normpath(os.path.join(d,p))
        if not os.path.exists(full): bad.append((l,'missing'))
        elif anchor and full.endswith('.md'):
            # check anchor heading
            heads=[re.sub(r'[^\w\- ]','',h.strip().lower()).replace(' ','-') for h in re.findall(r'^#+\s+(.*)$',open(full).read(),re.M)]
            if anchor not in heads: bad.append((l,'anchor?'))
    print(f,n,'links; bad:',bad)
