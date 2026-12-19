# investigations/polycomb/code/epitope.py
"""Identify published histone antibody calibration or interference studies in public archives."""
from helpers import *
import requests,time,sys,json

LOC=RET/'epitope'
LOC.mkdir(exist_ok=True)
QUERIES={
   'same_target':'"H3K36me2" AND "H3K27me3" AND ("ICeChIP" OR "antibody specificity" OR "epitope masking")',
   'neighbor':'("histone" AND "antibody" AND "peptide array") AND ("neighboring modifications" OR "epitope") AND ("H3K36" OR "H3K27")',
   'reagent':'"39255" AND "H3K36me2" AND ("peptide" OR "specificity")',
   'calibration':'TITLE_ABS:("histone" AND "antibody" AND ("specificity" OR "epitope") AND ("peptide arrays" OR "nucleosome" OR "histone marks"))'
}

def search():
    rows=[]
    for group,query in QUERIES.items():
        f=LOC/(group+'.json')
        if not f.exists():
            response=requests.get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',
                       params=dict(query=query,pageSize=100,format='json',resultType='lite'),timeout=(15,45))
            print(response.url,response.status_code,flush=True)
            response.raise_for_status()
            d=response.json()
            f.write_bytes(response.content)
            time.sleep(.6)
        else:d=json.loads(f.read_text())
        print(group,d['hitCount'],len(d['resultList']['result']),hash_file(f))
        for r in d['resultList']['result']:
            rows.append(dict(query=group,**{k:r.get(k) for k in ['id','pmcid','doi','title','pubYear','authorString','isOpenAccess']}))
    terms=pd.DataFrame(rows)
    assert len(terms)>0
    write(terms,TAB/'epitope_sources.tsv')
    print(terms[terms.title.str.contains('antibod|Specificity|quantitative ChIP|ICeChIP|specificity of',case=False,na=False)].drop_duplicates('id')[['pmcid','doi','title']].head(28).to_string(index=False))

if __name__=='__main__':search()
