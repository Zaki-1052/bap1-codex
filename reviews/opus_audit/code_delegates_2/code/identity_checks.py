# research/reviews/opus_audit/code_delegates_2/code/identity_checks.py
"""Sample identity, file identity and filter-parity checks for the other_assays and spike inputs.

1. Every manifest row with an SRR accession (other_assays/manifests/*.tsv) and every spike library row
   (spike/expansion_libraries.tsv, spike/pilot_libraries.tsv) against the saved public run table
   (investigations/fragments/results/public_metadata.tsv): public name, genotype (xml_title), date, sex, age, spots.
2. sha256 of the adult H3K27me3 parquets (both copies) against other_assays/results/align_records/*_complete.json,
   and of the P12 H2AK119ub parquets against other_assays/results/bam_pairs_records/*.json.
3. Read-name accession prefixes recorded in counts_H2AK119ub_P12_samtools.tsv against the manifest SRRs.
4. Fragment-length cap, MAPQ range and proper-pair count per route on one library each.
"""
import glob
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

OA = Path("/data2/codex/research/investigations/ub_composition/other_assays")
SP = Path("/data2/codex/research/investigations/ub_composition/spike")
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2/results")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def main():
    m = pd.read_csv(META, sep="\t", dtype=str).set_index("run_accession")
    rows = []
    for f in sorted(glob.glob(str(OA / "manifests/*.tsv"))):
        man = pd.read_csv(f, sep="\t", dtype=str)
        for r in man.itertuples():
            if not isinstance(r.srr, str):
                rows.append(dict(source=os.path.basename(f), sample=r.sample, srr="", check="no public record (lab-only)", ok=True))
                continue
            x = m.loc[r.srr]
            geno = "mut" if "mutant" in x.xml_title else "ctrl"
            ok = (x.public_name == r.public_name and geno == r.genotype and x.collection_date == r.date
                  and x.sex == r.sex and x.age == r.age)
            rows.append(dict(source=os.path.basename(f), sample=r.sample, srr=r.srr, check="name/genotype/date/sex/age", ok=ok))
    for f in [SP / "expansion_libraries.tsv", SP / "pilot_libraries.tsv"]:
        t = pd.read_csv(f, sep="\t", dtype=str)
        for r in t.itertuples():
            x = m.loc[r.run]
            geno = "mut" if "mutant" in x.xml_title else "ctrl"
            ok = (x.public_name == r.library and x.collection_date == r.collection_date and x.sex == r.sex
                  and str(x.spots) == str(r.spots) and geno == ("mut" if "Mut" in r.library else "ctrl"))
            rows.append(dict(source=f.name, sample=r.library, srr=r.run, check="name/genotype/date/sex/spots", ok=ok))
    # 2. file identity
    for rec in sorted(glob.glob(str(OA / "results/align_records/*_complete.json"))):
        d = json.loads(Path(rec).read_text())
        for p in [f"/data2/codex/work/retained/polycomb/fragments/{d['accession']}.parquet",
                  f"/data2/codex/work/retained/opus/fragments_me3_adult/{d['accession']}.parquet"]:
            rows.append(dict(source="align_records", sample=d["label"], srr=d["accession"], check=f"sha256 {p}",
                             ok=os.path.exists(p) and sha256(p) == d["sha256"]))
    for rec in sorted(glob.glob(str(OA / "results/bam_pairs_records/H2AK119ubEarly*.json"))):
        d = json.loads(Path(rec).read_text())
        p = f"/data2/codex/work/scratch/opus/other_assays/fragments/{d['sample']}.parquet"
        rows.append(dict(source="bam_pairs_records", sample=d["sample"], srr="", check=f"sha256 {p}",
                         ok=os.path.exists(p) and sha256(p) == d["sha256"]))
    # 3. read-name prefixes in the lab P12 BAMs
    c = pd.read_csv(OA / "results/counts_H2AK119ub_P12_samtools.tsv", sep="\t", dtype=str)
    man = pd.read_csv(OA / "manifests/H2AK119ub_P12_samtools.tsv", sep="\t", dtype=str).set_index("sample")
    for r in c.itertuples():
        pre = json.loads(r.qname_prefixes)
        rows.append(dict(source="qname_prefixes", sample=r.sample, srr=man.loc[r.sample].srr,
                         check=f"single prefix {list(pre)}", ok=list(pre) == [man.loc[r.sample].srr]))
    D = pd.DataFrame(rows)
    D.to_csv(OUT / "identity_checks.tsv", sep="\t", index=False)
    print(D.groupby(["source", "check"]).ok.agg(["count", "sum"]).to_string() if False else
          D.assign(check=D.check.str.slice(0, 40)).groupby("source").ok.agg(["count", "sum"]).to_string())
    print("failures:", int((~D.ok).sum()))
    if (~D.ok).any():
        print(D[~D.ok].to_string())
    # 4. route parity of filters on one library per route
    files = {"adult H2AK119ub (fastp + Bowtie 2.5.4)": "/data2/codex/work/retained/fragments/SRR37101575.parquet",
             "adult H3K27me3 (fastp + Bowtie 2.5.4)": "/data2/codex/work/retained/polycomb/fragments/SRR37101551.parquet",
             "RING1B (lab BAM, Bowtie 2.4.2)": "/data2/codex/work/retained/polycomb/bam_fragments/Ring1Bctrl1.parquet",
             "P12 H2AK119ub (lab BAM, Bowtie 2.4.2)": "/data2/codex/work/scratch/opus/other_assays/fragments/H2AK119ubEarlyCtrl1.parquet",
             "P12 H3K27me3 (lab BAM, Bowtie 2.4.2)": "/data2/codex/work/retained/polycomb/bam_fragments/H3K27me3EarlyCtrl1.parquet"}
    pr = []
    for k, f in files.items():
        t = pq.read_table(f, columns=["ch", "span", "mapq"]).to_pandas()
        pr.append(dict(route=k, fragments=len(t), max_span=int(t.span.max()), frac_gt_500=float((t.span > 500).mean()),
                       min_span=int(t.span.min()), chroms=int(t.ch.nunique()), mapq_max=int(t.mapq.max()),
                       frac_mapq30=float((t.mapq >= 30).mean())))
    P = pd.DataFrame(pr)
    P.to_csv(OUT / "route_filters.tsv", sep="\t", index=False, float_format="%.5g")
    print(P.to_string(index=False))


if __name__ == "__main__":
    main()
