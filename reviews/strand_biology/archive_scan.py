# reviews/strand_biology/archive_scan.py
"""Targeted NCBI archive metadata search for public granule-cell methylation studies."""
import argparse
import csv
import datetime
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path


def get(db, endpoint, **params):
    time.sleep(1)
    query = urllib.parse.urlencode({"db":db,"retmode":"json",**params})
    with urllib.request.urlopen(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{endpoint}.fcgi?{query}",
                                timeout=30) as r:
        return json.load(r)


def search():
    return [
        ("Q1",'("cerebellar granule" OR "granule cells" OR "granule neurons") AND (Dnmt3a OR "Dnmt3a_cKO" OR Tet3 OR "Neurod1-Cre") AND "Mus musculus"[Organism]'),
        ("Q2",'(cerebellum OR cerebellar) AND Dnmt3a AND "Mus musculus"[Organism]'),
        ("Q3",'("granule cells" OR "granule neuron" OR "granule cell") AND (bisulfite OR WGBS OR methylc OR oxbs) AND "Mus musculus"[Organism]'),
        ("Q4",'"MeCP2 nuclear dynamics" OR "MeCP2 nuclear dynamics in live neurons" OR "NeuroD1-EGFP-Rpl10a-JP241"'),
    ]


def scan(db, out):
    ids={}
    logs={}
    for key,term in search():
        r=get(db,"esearch",term=term,retmax=1000)["esearchresult"]
        logs[key]=dict(original_query=term,**r)
        print(db,key,r["count"],r.get("warninglist",""),r.get("errorlist",""),flush=True)
        for uid in r["idlist"]:
            ids.setdefault(uid,[]).append(key)
    (out/(db+"_search.json")).write_text(json.dumps(logs,indent=2)+"\n")
    if len(ids)>500:
        print("List over 500. Check whether the query needs refinement.",flush=True)
        return
    with (out/(db+"_hits.tsv")).open("x") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["id","queries","accession","title"])
        for start in range(0,len(ids),50):
            part=list(ids)[start:start+50]
            records=get(db,"esummary",id=",".join(part))["result"]
            for uid in part:
                item=records[uid]
                if db=="sra":
                    import xml.etree.ElementTree as ET
                    root=ET.fromstring("<set>"+item["expxml"]+"</set>")
                    acc=root.find("Study").attrib["acc"]
                    title=root.find("Summary/Title").text
                else:
                    acc=item["accession"]
                    title=item["title"]
                w.writerow([uid,",".join(ids[uid]),acc,title])


p=argparse.ArgumentParser(description=__doc__)
p.add_argument("out",type=Path)
args=p.parse_args()
args.out.mkdir(parents=True,exist_ok=False)
print(datetime.datetime.now(datetime.timezone.utc),flush=True)
for archive in ("gds","sra"):
    scan(archive,args.out)
print(datetime.datetime.now(datetime.timezone.utc),flush=True)
