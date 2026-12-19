# reviews/paper_supplement/verify.py
"""Recount all S1F estimates from the downloadable membership file with standard Python."""
import csv
import gzip
import math
from pathlib import Path
import sys

folder = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def odds(a, n, c, m):
    return math.log2((a+.5)/(n-a+.5))-math.log2((c+.5)/(m-c+.5))


def flag(row, key):
    return {"True":True, "False":False}[row[key]]


def check():
    with gzip.open(folder/"membership.tsv.gz", mode="rt") as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    source = read(folder/"archive.tsv")
    archived = {(r["QuerySet"],r["TargetSet"]):r for r in source}
    assert len(archived) == len(source) == 32
    revised = read(folder/"estimates.tsv")
    assert {(r["query"],r["target"]) for r in revised} == set(archived)
    assert len(revised) == 32
    reversed_signs = 0
    mark_pc1 = 0
    for r in revised:
        q, t = r["query"],r["target"]
        old = archived[q,t]
        a, n, k, total = [int(old[col]) for col in
                          ("observed","n_query","n_target_in_universe","n_universe")]
        # Recreate the historical subtraction, including cases of inadequate support.
        assert abs(float(old["log2OR"]) - odds(a,n,k-a,total-n)) < 0.00005
        assert float(old["log2OR"]) == float(r["archived_log2OR"])
        assay, label = q.rsplit("_",1)
        selected, other = [], []
        for row in records:
            if row["assay"] == assay:
                group = selected if flag(row,label) else other
                group.append(flag(row,t))
        counts = sum(selected),len(selected),sum(other),len(other)
        assert counts == tuple(int(r[col]) for col in ("hits","n","other_hits","other_n"))
        assert abs(float(r["log2OR"]) - odds(*counts)) < 1e-12
        changed = float(old["log2OR"]) * odds(*counts) < 0
        assert changed == flag(r,"changed_sign")
        reversed_signs += changed
        if assay != "DEG" and t.startswith("PC1_"):
            assert not changed and float(r["matched_log2ratio"]) * odds(*counts) > 0
            mark_pc1 += 1
    print("Verified",len(records),"intervals contributing to",len(revised),"comparisons.")
    print(reversed_signs,"signs changed. All",mark_pc1,
          "histone mark comparisons with PC1 change retained direction, including after matching.")


if __name__ == "__main__":
    check()
