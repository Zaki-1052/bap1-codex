# investigations/polycomb/code/epitope_text.py
"""Retrieve legitimate public article XML and identify passages on H3 K36/K27 selectivity."""
from epitope import *
from xml.etree import ElementTree as ET

def identify():
    queries=['TITLE:"antibody specificity" AND TITLE_ABS:"histone modifications"','TITLE:"histone" AND TITLE:"antibody" AND TITLE_ABS:"chromatin immunoprecipitation"',
            'TITLE_ABS:"ICeChIP" AND ("H3K36me2" OR "H3K27me3")','TITLE:"histone antibodies" AND TITLE_ABS:"peptide"']
    terms=[]
    for j,query in enumerate(queries,1):
        f=LOC/f'specific{j}.json'
        if not f.exists():
            reply=requests.get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',
                   params=dict(query=query,pageSize=100,format='json',resultType='lite'),timeout=(30,60))
            reply.raise_for_status()
            f.write_bytes(reply.content)
            print(reply.url,hash_file(f),flush=True)
            time.sleep(.55)
        for rec in json.loads(f.read_text())['resultList']['result']:
            terms.append(dict(search=j,**{k:rec.get(k) for k in ['id','pmcid','doi','title','pubYear','isOpenAccess']}))
    a=pd.DataFrame(terms).drop_duplicates('id')
    write(a,TAB/'epitope_focused.tsv')
    print(a[['pmcid','doi','title']].head(25).to_string(index=False))

def get(identifiers):
    rows=[]
    for pmc in identifiers:
        assert pmc.startswith('PMC') and pmc[3:].isdigit()
        f=LOC/(pmc+'.xml')
        url=f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML'
        if not f.exists():
            reply=requests.get(url,timeout=(30,60))
            print(url,reply.status_code,len(reply.content),flush=True)
            time.sleep(.6)
            if reply.status_code==404:
                print('No XML accessible via this route',pmc,flush=True)
                continue
            reply.raise_for_status()
            f.write_bytes(reply.content)
        r=ET.parse(f)
        def txt(x):return ''.join(x.itertext())
        main=r.find('.//article-meta')
        title=txt(main.find('.//article-title'))
        doi=next(x.text for x in main.findall('article-id') if x.attrib.get('pub-id-type')=='doi')
        n=0
        for i,x in enumerate(r.findall('.//body//p')):
            s=txt(x)
            if 'K36' in s and any(w in s for w in ['antibod','specific','K27','recognition']):
                n+=1;print(pmc,i,s[:370],flush=True)
        for i,x in enumerate(r.findall('.//table')):
            if 'K36' in txt(x) or '39255' in txt(x):print('table',pmc,i,txt(x)[:430])
        rows.append(dict(id=pmc,source=url,sha256=hash_file(f),title=title,doi=doi,matched=n))
    if rows:print(pd.DataFrame(rows).to_string(index=False),flush=True)

if __name__=='__main__':
    if sys.argv[1]=='search':identify()
    elif sys.argv[1]=='get':get(sys.argv[2:])
    else:raise ValueError(sys.argv[1])
