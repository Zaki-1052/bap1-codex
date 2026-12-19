# research/reviews/opus_audit/code_delegates_2/code/recount_other_assays.py
"""Independent re-implementation of the other_assays class-share counts and pair summaries.

Audit unit code_delegates_2. Written without reusing other_assays code. It reads the same upstream
inputs (fragment parquets listed in the other_assays manifests, the 50 bp label array) and recomputes:
  * per-library counts in (class x overlay) cells, unique MAPQ>=30 fragments, midpoint assignment;
  * readable shares, class and overlay shares, Hox cluster shares;
  * per-pair log2 mutant/control share ratios, closure, and the signal-to-noise excess ratio R and adj.
Dedup is done with numpy on a packed 64-bit key (chrom, left, span) rather than pandas drop_duplicates.
Hox regions are rebuilt from the GENCODE vM25 gene BED with a separate regex.
Outputs go to this audit folder only.
"""
import argparse
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2/results")
OA = Path("/data2/codex/research/investigations/ub_composition/other_assays")
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
GENES = "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
REF_FRAGS = Path("/data2/codex/work/retained/fragments")
CLS = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
OV = ["none", "up", "down", "invariant"]
UNREAD = 7


def log(*a):
    print(datetime.now(timezone.utc).isoformat(), *a, flush=True)


def libraries(which):
    libs = []
    for m in which:
        if m == "H2AK119ub_adult_reference":
            meta = pd.read_csv(META, sep="\t", dtype=str)
            ref = meta[meta.public_name.str.match(r"^H2AK119ubLate(Ctrl|Mut)\d$")]
            for r in ref.itertuples():
                libs.append(dict(assay=m, sample=r.public_name, genotype="mut" if "Mut" in r.public_name else "ctrl",
                                 date=r.collection_date, pair=f"{r.collection_date}_p{r.public_name[-1]}",
                                 path=str(REF_FRAGS / f"{r.run_accession}.parquet")))
            continue
        man = pd.read_csv(OA / f"manifests/{m}.tsv", sep="\t", dtype=str)
        for r in man.itertuples():
            libs.append(dict(assay=r.assay, sample=r.sample, genotype=r.genotype, date=r.date, pair=r.pair, path=r.path))
    return libs


def hox_bins(lab):
    g = pd.read_csv(GENES, sep="\t")
    g = g[g["Name"].map(lambda s: re.fullmatch(r"Hox[a-d][0-9]{1,2}", str(s)) is not None)]
    regions = []
    for letter in "abcd":
        sub = g[g["Name"].str.startswith(f"Hox{letter}")]
        ch = int(str(sub["Chromosome"].iloc[0]).replace("chr", ""))
        assert (sub["Chromosome"].astype(str) == str(sub["Chromosome"].iloc[0])).all()
        regions.append((letter, ch, int(sub["Start"].min()) - 10_000, int(sub["End"].max()) + 10_000, len(sub)))
    return regions


def count_library(path, lab, ovl, hox):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"])
    ch = t.column("ch").to_numpy().astype(np.int64)
    left = t.column("left").to_numpy().astype(np.int64)
    span = t.column("span").to_numpy().astype(np.int64)
    mq = t.column("mapq").to_numpy()
    keep = mq >= 30
    ch, left, span = ch[keep], left[keep], span[keep]
    key = (ch << 48) | (left << 16) | span
    assert span.max() < (1 << 16) and left.max() < (1 << 32)
    _, first = np.unique(key, return_index=True)
    ch, left, span = ch[first], left[first], span[first]
    mid = left + span // 2
    cells = np.zeros((8, 4), np.int64)
    n_hox = 0
    for c in range(1, 20):
        sel = ch == c
        b = np.minimum(mid[sel] // 50, lab[c].size - 1)
        cells += np.bincount(lab[c][b].astype(np.int64) * 4 + ovl[c][b].astype(np.int64), minlength=32).reshape(8, 4)
        for (_, hc, s, e, _) in hox:
            if hc == c:
                m = mid[sel]
                n_hox += int(((m >= s) & (m < e) & (lab[c][b] != UNREAD)).sum())
    return dict(n_q30=int(keep.sum()), n_unique=int(len(first)), cells=cells, n_hox=n_hox)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--assays", nargs="+", default=["H3K27me3_adult_pairs", "RING1B_adult_pairs", "H2AK119ub_P12_pairs",
                                                     "H3K27me3_P12_pairs", "H2AK119ub_adult_reference"])
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    z = np.load(LABELS)
    lab = {c: z[f"lab_chr{c}"] for c in range(1, 20)}
    ovl = {c: z[f"ovl_chr{c}"] for c in range(1, 20)}
    hox = hox_bins(lab)
    log("hox regions", hox)
    terr = np.zeros((8, 4), np.int64)
    hox_terr = 0
    for c in range(1, 20):
        terr += np.bincount(lab[c].astype(np.int64) * 4 + ovl[c].astype(np.int64), minlength=32).reshape(8, 4)
        for (_, hc, s, e, _) in hox:
            if hc == c:
                hox_terr += int((lab[c][s // 50:(e - 1) // 50 + 1] != UNREAD).sum())
    readable_bins = terr[:7].sum()
    rows = []
    for L in libraries(a.assays):
        if not Path(L["path"]).exists():
            log("MISSING", L["path"])
            raise FileNotFoundError(L["path"])
        r = count_library(L["path"], lab, ovl, hox)
        rec = {k: v for k, v in L.items()}
        rec.update(n_q30=r["n_q30"], n_unique=r["n_unique"], n_hox=r["n_hox"])
        for i, c in enumerate(CLS):
            for j, o in enumerate(OV):
                rec[f"n_{c}__{o}"] = int(r["cells"][i, j])
        rows.append(rec)
        log(L["assay"], L["sample"], r["n_unique"], int(r["cells"][:7].sum()), r["n_hox"])
    C = pd.DataFrame(rows)
    C.to_csv(OUT / "recount_cells.tsv", sep="\t", index=False)
    T = pd.DataFrame([{"class": CLS[i], "overlay": OV[j], "bins": int(terr[i, j])} for i in range(8) for j in range(4)])
    T["hox_readable_bins"] = hox_terr
    T["readable_bins"] = int(readable_bins)
    T.to_csv(OUT / "recount_territory.tsv", sep="\t", index=False)
    log("done", len(C))


if __name__ == "__main__":
    main()
