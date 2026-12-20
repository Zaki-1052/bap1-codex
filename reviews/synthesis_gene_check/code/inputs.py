# reviews/synthesis_gene_check/code/inputs.py
"""Obtain the adult genomic populations without the Phase 2 selection columns."""
from pathlib import Path
import os
import hashlib
import numpy as np
import pandas as pd
import bioframe as bf

R = Path(os.environ["RESEARCH"])
W = Path(os.environ["WORK"])
P = Path(os.environ["REPOS"])
HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "results"
CORE = R / "results/core"
D = R / "investigations/discordance/results"
C = R / "reviews/final/coordinates"
S = R / "investigations/cohorts/results/deep_EM_evoC.tsv"
GEN = R / "investigations/acquisition/results/tiles.tsv"
RNA = R / "investigations/rna/tables/salmon_adult_adjusted_genes.tsv"
KEY = ["chrom", "start", "end"]
AUTO = [f"chr{i}" for i in range(1, 20)]
CHECKED = {}
FIELD = ["mc", "hmc", "modc", "total_c"]

def register(path):
    if path not in CHECKED:
        with open(path,"rb") as f:
            CHECKED[path] = hashlib.file_digest(f,"sha256").hexdigest()
    return path

def report_inputs(label):
    rows = []
    for p, digest in CHECKED.items():
        for pref, location in [("research",R), ("work",W), ("repos",P)]:
            if p.is_relative_to(location):
                rows.append([pref, str(p.relative_to(location)),p.stat().st_size,digest])
                break
        else:
            raise RuntimeError(p)
    save(pd.DataFrame(rows, columns=["root","path","bytes","sha256"]), label+"_inputs.tsv")

def read(path, **kwargs):
    return pd.read_csv(register(path), sep="\t", **kwargs)

def save(table, name):
    table.to_csv(OUT / name, sep="\t", index=False, na_rep="NA", float_format="%.12g")

def dna_libraries():
    link = read(S)
    assert link.tag.is_unique and len(link) == 24
    group = ["condition", "sex", "batch", "sample", "em_sample"]
    pools = link.groupby(group).size().reset_index(name="mice").sort_values(group)
    assert len(pools)==8 and pools["sample"].is_unique and pools.em_sample.is_unique
    assert (pools.mice==3).all()
    manifest = read(R/"manifests/evoc_samples.tsv")
    adult = manifest.query("stage=='adult'").set_index("sample_id").loc[pools['sample']]
    assert adult.condition.str[:1].tolist() == pools.condition.str[:1].tolist()
    assert adult.batch.tolist()==pools.batch.tolist()
    assert adult.sex.str[0].str.upper().tolist()==pools.sex.tolist()
    for k in ["batch","sex"]:
        sets = [set(g.tag) for _,g in link.groupby(k)]
        assert len(sets)==2 and not sets[0] & sets[1]
    assert pools.em_sample.tolist()==[a+"_"+b+str(c) for a in ("ctrl","mut") for b in ("F","M") for c in (1,2)]
    juvenile = manifest.query("stage=='P12'").sort_values(["condition","sex","sample_id"])
    assert juvenile.condition.tolist() == ["control"]*4+["mutant"]*4
    assert juvenile.sample_id.str[-1].tolist()==["1","2"]*4
    return pools, juvenile.sample_id.tolist()

def intervals():
    mask = read(D/"mask.tsv.gz")
    ann = read(CORE/"genes.tsv.gz")
    assert ann.gene_type.eq("protein_coding").all()
    ann["iso"] = (bf.count_overlaps(ann[KEY], ann[KEY])["count"].to_numpy()==1)
    assert np.array_equal(ann.iso, ~ann.overlapping_gene)
    assert np.array_equal(np.where(ann.strand=="+",ann.start,ann.end-1),ann.tss)
    a = {}
    for kind in ["genes","peaks"]:
        f = read(C / f"adult_{kind}.tsv.gz", low_memory=False)
        f["start"] = f.zero_based_start
        f["end"] = f.exclusive_end
        b = read(C / f"adult_{kind}.bed.gz",header=None,names=KEY+["gene_id" if kind=="genes" else "Annotation"])
        assert len(b.merge(f,how="inner",validate="one_to_one")) == len(b) == len(f)
        f["clean"] = (bf.count_overlaps(f[KEY], mask)["count"].to_numpy()==0)
        f["use"] = f.clean & f.eligible
        if kind=="genes":
            f = f.merge(ann[KEY+["gene_id","tss","strand","iso"]],how="left",validate="one_to_one")
            assert f.iso.notna().all()
        a[kind] = f
    return a["genes"], a["peaks"]
