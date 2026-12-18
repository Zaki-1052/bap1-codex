# investigations/development/code/external_metadata.py
"""Record GEO sample labels, genome build evidence, UCSC chain identities, and publication metadata."""
import re
from collections import defaultdict
import gzip
import shutil
from list_geo import *

def sample_metadata(gse):
    f=GEO/f"{gse}_samples.soft"
    if not f.exists():
        r=requests.get("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi",params=dict(acc=gse,targ="gsm",form="text",view="brief"),timeout=50)
        r.raise_for_status()
        assert r.text.startswith("^SAMPLE")
        f.write_bytes(r.content)
    groups=re.split(r"[\r\n]+(?=\^SAMPLE = )",f.read_text())
    rec=[]
    for group in groups:
        seen=defaultdict(list)
        for line in group.splitlines():
            if " = " in line:
                key,val=line.split(" = ",1)
                seen[key].append(val)
        assert len(seen["^SAMPLE"])==1
        wanted=["title","source_name_ch1","characteristics_ch1","library_strategy","supplementary_file","relation"]
        row={k:" | ".join(seen["!Sample_"+k]) for k in wanted}
        row["sample"]=seen["^SAMPLE"][0]
        row["build_notes"]=" | ".join([s for s in seen["!Sample_data_processing"] if re.search(r"mm(9|10)|GRCm|NCBI37|build",s,re.I)])
        rec.append(row)
    df=pd.DataFrame(rec)
    write(df,HERE/"results"/f"{gse}_samples.tsv")
    print(gse,len(df),df.build_notes.str[:160].value_counts().head().to_dict(),flush=True)

def chain(direction):
    build=direction.split("To")[0]
    f=W/f"reference_data/{direction}.over.chain.gz"
    u=f"https://hgdownload.soe.ucsc.edu/goldenPath/{build}/liftOver/{f.name}"
    if not f.is_file():
        r=requests.get(u,timeout=90)
        r.raise_for_status()
        f.write_bytes(r.content)
    with gzip.open(f,"rb") as r,open(f.with_suffix(""),"wb") as w:
        shutil.copyfileobj(r,w)
    print(u,hash_file(f),flush=True)

if __name__=="__main__":
    for d in ["mm9ToMm10","mm10ToMm9"]:
        chain(d)
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(sample_metadata,["GSE60731","GSE166423","GSE212441"]))
