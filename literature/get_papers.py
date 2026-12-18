# research/literature/get_papers.py
"""Resolve public bibliographic records. Store reading copies of public full-text articles in work only."""
from pathlib import Path
import os
import json
import argparse
from concurrent.futures import ThreadPoolExecutor
from xml.etree import ElementTree
import requests
import csv
import re
import time
from urllib.parse import quote

HERE=Path(__file__).resolve().parent
OUT=Path(os.environ["WORK"])/"downloads/literature"
OUT.mkdir(parents=True,exist_ok=True)
URL="https://www.ebi.ac.uk/europepmc/webservices/rest/"

def get(url,params=None):
    for n in range(3):
        try:
            r=requests.get(url,params=params,timeout=(10,30))
            if r.status_code not in (200,404,403):
                r.raise_for_status()
            return r
        except requests.RequestException as e:
            print(type(e).__name__,str(e)[:280],flush=True)
            if n==2:
                raise
            time.sleep(1+n)

def identifier(s):
    if s.startswith("PMC"):
        return "PMC_ID:"+s
    if s.isdigit():
        return f"(EXT_ID:{s} AND SRC:MED)"
    if s.startswith("10."):
        return "DOI:"+s
    raise ValueError(s)

def fetch(s):
    query=identifier(s)
    r=get(URL+"search",params={"query":query,"format":"json","resultType":"core"})
    r.raise_for_status()
    records=r.json()["resultList"]["result"]
    if not records and s.startswith("PMC"):
        r=get(URL+"search",params={"query":s,"format":"json","resultType":"core"})
        records=[a for a in r.json()["resultList"]["result"] if a.get('pmcid')==s]
    if len(records)!=1:
        raise RuntimeError((s, len(records)))
    t=records[0]
    pmc=t.get("pmcid")
    if s.startswith("PMC"):assert s==pmc
    if s.startswith("10."):assert s.lower()==t['doi'].lower()
    name=pmc or ("pmid"+t["id"])
    (OUT/f"{name}.json").write_text(json.dumps(t,indent=1))
    summary={k:t.get(k) for k in ["id","pmcid","doi","authorString","title","pubYear","firstPublicationDate","isOpenAccess"]}
    summary["journal"]=t.get("journalInfo",{}).get("journal",{}).get("title")
    summary["requested"]=s
    summary["reading_copy"]="metadata only"
    summary["copy_source"]=""
    if pmc:
        f=OUT/f"{pmc}.xml"
        if not f.exists():
            base_url="https://pmc-oa-opendata.s3.amazonaws.com/"
            listing=get(base_url,params={"list-type":"2","prefix":pmc+"."})
            keys=[e.text for e in ElementTree.fromstring(listing.content).findall(".//{*}Key")]
            papers=[k for k in keys if re.match(r"^"+pmc+r"[.]([0-9]+)/"+pmc+r"[.]([0-9]+)[.]xml$",k)]
            if papers:
                key=sorted(papers,key=lambda z:int(z.split(".")[1].split("/")[0]))[-1]
                xml=get(base_url+key)
                assert xml.status_code==200 and "<article" in xml.text
                f.write_bytes(xml.content)
                (OUT/f"{pmc}.source").write_text(base_url+key)
        if (OUT/f"{pmc}.source").exists():
            summary["copy_source"]=(OUT/f"{pmc}.source").read_text()
        if f.exists():
            root=ElementTree.parse(f).getroot()
            body=root.find("body")
            if body is not None:
                lines=[]
                for a in body.iter():
                    if a.tag in ("title","p","label"):
                        lines.append(re.sub(r"\s+"," ","".join(a.itertext())))
                (OUT/f"{pmc}.txt").write_text("\n".join(lines))
                summary["reading_copy"]="PMC public full text"
    print(s,name,summary["reading_copy"],flush=True)
    return summary

def main():
    p=argparse.ArgumentParser()
    p.add_argument("set")
    p.add_argument("ids",nargs="+")
    args=p.parse_args()
    records=[]
    with ThreadPoolExecutor(3) as t:
        jobs={s:t.submit(fetch,s) for s in args.ids}
        for s,job in jobs.items():
            try:
                records.append(job.result())
            except Exception as e:
                print("unresolved",s,str(e)[:330],flush=True)
    if records:
        with (HERE/f"{args.set}.tsv").open("w") as h:
            out=csv.DictWriter(h,fieldnames=records[0].keys(),delimiter="\t")
            out.writeheader()
            out.writerows(records)
    if len(records)!=len(args.ids):
        raise RuntimeError(f"{len(records)}/{len(args.ids)} papers retrieved")

if __name__=="__main__":
    main()
