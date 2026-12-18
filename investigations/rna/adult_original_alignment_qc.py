#!/usr/bin/env python
# research/investigations/rna/adult_original_alignment_qc.py
"""Summarize original adult SRA-to-fastp-to-STAR library provenance."""
import argparse
import csv
import json
from pathlib import Path
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument("rna_data",type=Path)
p.add_argument("tables",type=Path)
a=p.parse_args()
bio=pd.read_table(a.tables/"public_rnaseq_biology.tsv")
manifest=pd.read_table(a.tables/"public_rnaseq_samples.tsv")
m=bio[bio.stage=="adult"].merge(manifest[["accession","read_count"]],on="accession",validate="1:1")
rows=[]
for sample in m.itertuples():
    name=sample.public_name
    fastp=json.load(open(a.rna_data/"fastqs/trimmed"/f"{name}.json"))
    before=fastp["summary"]["before_filtering"]
    after=fastp["summary"]["after_filtering"]
    stats={}
    with (a.rna_data/"aligned"/f"{name}_Log.final.out").open() as h:
        for line in h:
            if "|" in line:
                key,val=(x.strip() for x in line.split("|",1))
                stats[key]=val
    attrs={"public_name":name,"accession":sample.accession,"condition":sample.condition,
           "age_days":sample.age_days,"sex":sample.sex,
           "SRA_raw_pairs":sample.read_count,
           "fastp_raw_pairs":before["total_reads"]//2,
           "fastp_trimmed_pairs":after["total_reads"]//2,
           "fastp_q30_raw":before["q30_rate"],
           "fastp_q30_trimmed":after["q30_rate"],
           "fastp_gc_raw":before["gc_content"],
           "STAR_input_pairs":int(stats["Number of input reads"]),
           "STAR_unique_pairs":int(stats["Uniquely mapped reads number"]),
           "STAR_unique_pct":float(stats["Uniquely mapped reads %"].rstrip("%")),
           "STAR_multi_pct":float(stats["% of reads mapped to multiple loci"].rstrip("%")),
           "STAR_unmapped_short_pct":float(stats["% of reads unmapped: too short"].rstrip("%"))}
    assert attrs["SRA_raw_pairs"]==attrs["fastp_raw_pairs"]
    assert attrs["fastp_trimmed_pairs"]==attrs["STAR_input_pairs"]
    attrs["fastp_retained_fraction"]=attrs["fastp_trimmed_pairs"]/attrs["SRA_raw_pairs"]
    command_lines=(a.rna_data/"aligned"/f"{name}_Log.out").read_text().splitlines()
    idx=command_lines.index("##### Final effective command line:")
    attrs["STAR_final_command"]=command_lines[idx+1].strip()
    rows.append(attrs)
with (a.tables/"adult_original_alignment_qc.tsv").open("w") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t")
    w.writeheader()
    w.writerows(rows)
print(pd.DataFrame(rows).groupby("condition")[["fastp_retained_fraction","fastp_q30_raw","STAR_unique_pct",
                                               "STAR_multi_pct","STAR_unmapped_short_pct"]].agg(["min","mean","max"]).to_string())
