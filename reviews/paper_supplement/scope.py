# reviews/paper_supplement/scope.py
"""Inventory links to the overlap samplers and distinguish the supplementary Hox test."""
from pathlib import Path
from itertools import combinations
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
import pandas as pd

paper, out = map(Path, sys.argv[1:])
supp = paper / "Supplementary"
pattern = re.compile(
    r"label[-_ ]shuffle|ls_test|rhyper|randomizeRegions|crosswisePermTest|resampleRegions|"
    r"regioneR|workdir/overlap|log2OR|p_perm|perm_p|n_perm|\bpermut\w*|\.shuffle\(|S1_overlap_cmpt", re.I)
files = []
for path in sorted(supp.rglob("*")):
    ext = path.suffix.lower()
    if ext not in {".r",".py",".ipynb",".sh",".md",".tsv",".csv"}:
        continue
    if ext == ".ipynb":
        parts = ["".join(c["source"]) for c in json.loads(path.read_text())["cells"]]
        text = "\n".join(parts)
        scope = "cell source"
    elif ext in {".tsv",".csv"}:
        with path.open() as f:
            text = f.readline()
        scope = "header"
    else:
        text = path.read_text()
        scope = "full"
    hits = ", ".join(sorted(set(pattern.findall(text))))
    files.append(dict(path=str(path.relative_to(paper)), scope=scope, matches=hits,
                      scanned_text_sha256=hashlib.sha256(text.encode()).hexdigest()))
    if hits:
        print(path.relative_to(paper),scope,hits)
pd.DataFrame(files).to_csv(out/"scope.tsv",sep="\t",index=False)
print("Files scanned",len(files))

extra = []
def identified(path):
    extra.append([path, hashlib.sha256(path.read_bytes()).hexdigest()])
    return path


with zipfile.ZipFile(identified(paper/"METHODS_hic_analysis.docx")) as doc:
    ns = {"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    paragraphs = ET.fromstring(doc.read("word/document.xml")).findall(".//w:p",ns)
    texts = ["".join(t.text or "" for t in p.findall(".//w:t",ns)) for p in paragraphs]
    i = next(i for i,x in enumerate(texts) if "Fig1_P13_K27me3/K27ac_in_cmpt" in x)
    print("Methods table, starting at paragraph index",i,texts[i:i+7])
    assert any("Welch two-sample t-test (displayed p)" in x for x in texts)


def relabel(x):
    # One member of each complementary pair by fixing index 0 in the first arm.
    def delta(indices):
        return abs(x[list(indices)].mean() - np.delete(x,indices).mean())
    observed = delta([0,1,2])
    draws = [delta([0,i,j]) for i,j in combinations(range(1,6),2)]
    return sum(d >= observed-1e-12 for d in draws) / len(draws)


hox = supp / "S9_polycomb_trans_network"
records = []
for age in ["P13","adult"]:
    stats = pd.read_csv(identified(hox/"results"/f"hox_replicate_stats_{age}_public.csv"))
    svg = ET.parse(identified(hox/"panels"/f"F6F_hox_replicate_test_{age}_public.svg"))
    labels = [x for x in svg.getroot().itertext() if "perm p=" in x]
    selected = stats[stats.pair_set == "HoxHox"]
    assert list(selected.variant) == ["n3","n5","nfull"] and len(labels)==3
    for row, label in zip(selected.itertuples(),labels,strict=True):
        scores = np.asarray(json.loads(row.wt_scores) + json.loads(row.ko_scores))
        assert len(scores)==6 and row.n_perm==20
        result = relabel(scores)
        assert row.perm_p == result and f"perm p={result:.2f}" in label
        records.append(dict(age=age,variant=row.variant,wt_scores=row.wt_scores,ko_scores=row.ko_scores,
                            listed_t_p=row.t_p,listed_perm_p=row.perm_p,from_rounded_scores=result,
                            floor=.1,svg=label))
pd.DataFrame(records).to_csv(out/"hox_labels.tsv",sep="\t",index=False)
pd.DataFrame(extra,columns=["path","sha256"]).to_csv(out/"scope_inputs.tsv",sep="\t",index=False)
print("Six S9 Hox displayed p-values match the table and the 10 complementary genotype partitions.")
