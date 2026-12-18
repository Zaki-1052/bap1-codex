# investigations/fragments/metadata.py
"""Public primary Bap1 material. Extract only assay metadata and file checksums."""
from common import *
import requests
from xml.etree import ElementTree as ET
import time

HERE=Path(__file__).resolve().parent
DATA=HERE/'results'
RAW=W/'downloads/bap1'
TEMP=W/'scratch/fragments'
RET=W/'retained/fragments'
for f in [DATA,RAW,TEMP,RET]:f.mkdir(exist_ok=True,parents=True)
LINK=R/'investigations/rna/tables/public_bioproject_ena.tsv'

def query(db,ids,n):
    dst=RAW/f"{db}_part{n}.xml"
    if not dst.exists():
        api="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        for attempt in range(4):
            try:
                r=requests.get(api,params={"db":db,"retmode":"xml","id":",".join(ids)},timeout=(15,90))
                r.raise_for_status()
                root=ET.fromstring(r.content)
                assert len(root)==len(ids),(len(root),len(ids),r.text[:120])
                dst.write_bytes(r.content)
                time.sleep(.5)
                break
            except (AssertionError,requests.RequestException,ET.ParseError) as e:
                print(db,attempt,type(e).__name__,str(e)[:90],flush=True)
                if attempt==3:raise
                time.sleep(3+3*attempt)
    print(db,n,len(ids),hash_file(dst),flush=True)
    return ET.parse(dst).getroot()

def collect():
    bioproject=read(LINK).sort_values("run_accession")
    assert len(bioproject)==105 and bioproject.run_accession.is_unique and bioproject.sample_accession.is_unique
    assert bioproject.study_accession.eq('PRJNA1418631').all()
    print(LINK,hash_file(LINK),flush=True)
    rows=[];files=[]
    for n,sub in bioproject.groupby(np.arange(len(bioproject))//30):
        samples=query("biosample",sub.sample_accession.str[4:].to_list(),n)
        runs=query("sra",sub.run_accession.to_list(),n)
        for item in samples.findall("BioSample"):
            assert item.attrib["access"]=="public"
            attrs={x.attrib["attribute_name"]:x.text for x in item.findall("./Attributes/Attribute")}
            names=[x.text for x in item.findall("./Ids/Id") if x.attrib.get("db_label")=="Sample name"]
            assert len(names)==1
            rows.append(dict(sample_accession=item.attrib["accession"],public_name=names[0],
                  comment=item.findtext("./Description/Comment/Paragraph"),**attrs))
        for item in runs.findall("EXPERIMENT_PACKAGE"):
            title=item.findtext("./EXPERIMENT/TITLE")
            s=item.find("./SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']")
            for r in item.findall("./RUN_SET/RUN"):
                key=r.attrib["accession"]
                a=sorted([u.attrib for u in r.findall(".//SRAFile") if u.attrib.get("supertype")=="Original"],
                      key=lambda x:x["filename"])
                meta=dict(run_accession=key,xml_title=title,sample_check=s.text if s is not None else "",
                          spots=int(r.attrib['total_spots']),bases=int(r.attrib['total_bases']),n_files=len(a))
                for i,attributes in enumerate(a):
                    for name in ['filename','md5','size','url']:
                        meta[f'{name}{i+1}']=attributes.get(name,"")
                files.append(meta)
    merged=bioproject.merge(pd.DataFrame(rows),on='sample_accession',validate='one_to_one').merge(pd.DataFrame(files),on='run_accession',validate='one_to_one')
    assert len(merged)==105
    assert merged.apply(lambda x: x.xml_title in x.experiment_title,axis=1).all()
    z=merged[merged.sample_check.ne("")]
    assert (z.sample_check==z.sample_accession).all()
    print("Crosschecked BioSample ID",len(z))
    print(merged.columns.to_list())
    print(merged.groupby('xml_title').agg(n=('public_name','size'),distinct=('public_name','nunique'),
          ages=('age',lambda u:','.join(sorted(set(map(str,u))))),sex=('sex',lambda u:','.join(map(str,u))),
          n_originals=('n_files','sum'),n_urls=('url1',lambda u:u.ne('').sum())).to_string())
    write(merged,DATA/"public_metadata.tsv")

if __name__=="__main__":collect()
