#!/usr/bin/env python
# research/investigations/rna/prefetch_missing_sra_archives.py
"""Prefetch the two public normalized SRA archives whose original FASTQs lack URLs.

Download one at a time into a temporary path, verify published MD5 and size,
then place in the ordinary driver scratch directory. This overlaps network
retrieval with ongoing Salmon quantification without another quant process.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import subprocess
from xml.etree import ElementTree as ET

p=argparse.ArgumentParser()
p.add_argument("runs",type=Path)
p.add_argument("original",type=Path)
p.add_argument("scratch",type=Path)
a=p.parse_args()
original={r["accession"]:r for r in csv.DictReader(a.original.open(),delimiter="\t")}
missing={acc for acc,row in original.items() if not row["url1"] or not row["url2"]}
assert missing=={"SRR37101590","SRR37101592"}
root=ET.parse(a.runs).getroot()
for run in root.iter("RUN"):
    accession=run.attrib["accession"]
    if accession not in missing:continue
    objects=[f.attrib for f in run.findall(".//SRAFile") if f.attrib.get("semantic_name")=="SRA Normalized"]
    assert len(objects)==1
    source=objects[0]
    target=a.scratch/f"{accession}.sra"
    stage=a.scratch/f"{accession}.sra.prefetch"
    assert not target.exists(),"Driver's archive already exists; avoid duplicate retrieval"
    size=int(source["size"])
    assert shutil.disk_usage(a.scratch).free>size+2**30
    command=["curl","--fail","--silent","--show-error","--location","--retry","4",
             "--retry-connrefused","--continue-at","-","--connect-timeout","30","--max-time","3600",
             "--output",str(stage),source["url"]]
    print("Starting",accession,"bytes",size,flush=True)
    subprocess.run(command,check=True)
    assert stage.stat().st_size==size
    with stage.open("rb") as f:digest=hashlib.file_digest(f,"md5").hexdigest()
    assert digest==source["md5"]
    assert not target.exists(),"Driver began retrieval while prefetching"
    stage.rename(target)
    print("Verified",accession,"md5",digest,"size",size,flush=True)
