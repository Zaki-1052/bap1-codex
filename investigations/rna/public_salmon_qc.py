#!/usr/bin/env python
# research/investigations/rna/public_salmon_qc.py
"""Audit complete per-library Salmon output against deposited read metadata."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
p.add_argument("quant",type=Path)
a=p.parse_args()
bio=pd.read_table(a.tables/"public_rnaseq_biology.tsv")
manifest=pd.read_table(a.tables/"public_rnaseq_samples.tsv")
meta=bio.merge(manifest[["accession","route","read_count","base_count"]],on="accession",validate="1:1")
rows=[]
for sample in meta.itertuples():
    folder=a.quant/sample.accession
    q=folder/"quant.sf"
    m=folder/"aux_info/meta_info.json"
    if not q.is_file() or not m.is_file():
        continue
    d=json.load(m.open())
    assert int(d["num_processed"])==int(sample.read_count)
    assert d["percent_mapped"]>0
    header=q.open().readline().rstrip("\n")
    assert header=="Name\tLength\tEffectiveLength\tTPM\tNumReads"
    with q.open("rb") as f:
        digest=hashlib.file_digest(f,"sha256").hexdigest()
    qn=sum(1 for _ in q.open())-1
    rows.append(dict(accession=sample.accession,public_name=sample.public_name,stage=sample.stage,
        condition=sample.condition,age_days=sample.age_days,sex=sample.sex,route=sample.route,
        archive_read_pairs=sample.read_count,processed_pairs=d["num_processed"],
        mapped_pairs=d["num_mapped"],percent_mapped=d["percent_mapped"],
        library_types=",".join(d["library_types"]),salmon_version=d.get("salmon_version"),
        n_transcripts=qn,n_decoy_targets=d.get("num_decoy_targets"),
        quant_sf_sha256=digest))
complete=pd.DataFrame(rows)
assert len(complete)>=1 and complete.accession.is_unique
assert complete.n_transcripts.nunique()==1
# Keep snapshots when fewer than 24 libraries exist; full table used by report.
label="public_salmon_qc" if len(complete)==24 else f"public_salmon_qc_{len(complete)}_libraries"
complete.to_csv(a.tables/f"{label}.tsv",sep="\t",index=False)
print(complete.groupby(["stage","condition"]).agg(
      n=("accession","size"), min_mapping=("percent_mapped","min"),
      mean_mapping=("percent_mapped","mean"),max_mapping=("percent_mapped","max")).to_string())
