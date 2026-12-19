# research/reviews/opus_audit/upstream/code/heldout_ub_classes.py
"""Audit check (upstream unit, item 3 consequence): the O1 classes 'ub_other' and, by exclusion,
'flank' and 'quiet' depend on the lab control H2AK119ub consensus (Epi/K119ub_ctrl.bed), which is
built from SEACR calls on the SAME adult control H2AK119ub libraries whose shares O1 then compares.
Selecting regions on control signal biases mutant/control ratios (regression to the mean): in-peak
classes toward lower ratios, peak-free classes toward higher ratios.

Test: rebuild the 50 bp labels exactly as composition.py does, but with the H2AK119ub control peaks
replaced by
  ALL  : bp covered by >=2 of the six control SEACR calls (in-sample, same rule for every date)
  HO_d : bp covered by >=2 of the control SEACR calls from the OTHER collection dates (held out for date d)
and compute the O1 date effects for date d under ALL and HO_d. ALL - HO_d estimates the in-sample
selection effect at date d. Before that, the rebuild is validated by reproducing the archived labels
(labels_50bp.npz) bit-for-bit from the original K119ub_ctrl.bed.
Fragment counting reuses cre_exclusion.count-style logic (MAPQ>=30, drop duplicate (ch,left,span), midpoint).
Outputs: results/heldout_ub_effects.tsv, results/heldout_ub_validation.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from consensus_provenance import D, read as read_peaks, rule_multi_k  # noqa: E402

BIN = 50
FLANK = 5000
CHROMS = [f"chr{i}" for i in range(1, 20)]
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
READABLE = CLASSES[:-1]
CODE = {c: i for i, c in enumerate(CLASSES)}
EPI = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
GENES = Path("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
GAPS = Path("/data2/rs_256/workdir/Func_annotation_v2/mm10_gaps.bed")
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
FRAG_DIR = Path("/data2/codex/work/retained/fragments")
OUT = Path(__file__).resolve().parents[1] / "results"
UB_CTRL = {  # lab SEACR calls of the six adult control libraries -> public collection date
    "230927_i_3_BAP1_P56_ctrl_H2AK119ub_S5_aligned_reads_treat.stringent.sort_subtracted.bed": "2023-09-27",
    "240103_index_1_BAP1_P68_ctrl_1_H2AK119ub_S10_L001_aligned_reads_treat.stringent.sort_subtracted.bed": "2024-01-03",
    "240725-index-1-BAP1-P51-ctrl-1-H2AK119ub_S1_L007_aligned_reads_treat.stringent.sort_subtracted.bed": "2024-07-25",
    "240725-index-3-BAP1-P51-ctrl-2-H2AK119ub_S3_L007_aligned_reads_treat.stringent.sort_subtracted.bed": "2024-07-25",
    "250514_index_33_Bap1_P60_ctrl1_H2AK119ub_S5_L002_aligned_reads_treat.stringent.sort_subtracted.bed": "2025-05-14",
    "250514_index_35_Bap1_P60_ctrl2_H2AK119ub_S7_L002_aligned_reads_treat.stringent.sort_subtracted.bed": "2025-05-14",
}


def bed3(path):
    df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], comment="#", names=["chrom", "start", "end"], dtype={0: str})
    return df[df.chrom.isin(CHROMS)].copy()


def paint(mask, starts, ends):
    b0 = starts // BIN
    b1 = (ends - 1) // BIN + 1
    diff = np.zeros(mask.size + 1, dtype=np.int32)
    np.add.at(diff, b0, 1)
    np.add.at(diff, np.minimum(b1, mask.size), -1)
    mask |= np.cumsum(diff[:-1]) > 0


def build(ub_bed, base, rf, gaps, genes, fixed):
    labels = {}
    for chrom in CHROMS:
        nb = base[chrom].size
        m = {}
        for k, df in list(fixed.items()) + [("ub", ub_bed)]:
            m[k] = np.zeros(nb, dtype=bool)
            d = df[df.chrom == chrom]
            paint(m[k], d.start.to_numpy(np.int64), d.end.to_numpy(np.int64))
        active = m["ac"] | m["k4"] | m["atac"]
        lab = np.full(nb, CODE["quiet_inter"], dtype=np.uint8)
        g = np.zeros(nb, dtype=bool)
        d = genes[genes.chrom == chrom]
        paint(g, d.start.to_numpy(np.int64), d.end.to_numpy(np.int64))
        lab[g] = CODE["quiet_genic"]
        core = m["me3"] | active | m["ub"]
        w = FLANK // BIN
        cs = np.concatenate([[0], np.cumsum(core.astype(np.int32))])
        idx = np.arange(nb)
        near = (cs[np.clip(idx + w + 1, 0, nb)] - cs[np.clip(idx - w, 0, nb)]) > 0
        lab[near] = CODE["flank"]
        lab[m["ub"]] = CODE["ub_other"]
        lab[active & ~m["me3"]] = CODE["active"]
        lab[active & m["me3"]] = CODE["bivalent"]
        lab[m["me3"] & ~active] = CODE["me3_only"]
        gp = np.zeros(nb, dtype=bool)
        d = gaps[gaps.chrom == chrom]
        paint(gp, d.start.to_numpy(np.int64), d.end.to_numpy(np.int64))
        lab[(rf[chrom] < 0.5) | gp] = CODE["unreadable"]
        labels[chrom] = lab
    return labels


def counts_for(srr, labelsets):
    t = pq.read_table(FRAG_DIR / f"{srr}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    out = {k: np.zeros(len(CLASSES), np.int64) for k in labelsets}
    for ch, sub in t.groupby("ch"):
        c = f"chr{int(ch)}"
        mid = (sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN
        for k, labs in labelsets.items():
            mm = np.minimum(mid, labs[c].size - 1)
            out[k] += np.bincount(labs[c][mm], minlength=len(CLASSES))
    return out


def effects(rec, tag, date):
    sub = rec[rec.date == date]
    tot = sub[[f"{tag}_{c}" for c in READABLE]].sum(axis=1)
    r = {}
    for c in READABLE + ["quiet"]:
        if c == "quiet":
            s = (sub[f"{tag}_quiet_inter"] + sub[f"{tag}_quiet_genic"]) / tot
        else:
            s = sub[f"{tag}_{c}"] / tot
        r[c] = np.log2(s[sub.genotype == "mut"]).mean() - np.log2(s[sub.genotype == "ctrl"]).mean()
    r["me3_only_minus_quiet"] = r["me3_only"] - r["quiet"]
    return r


def main():
    z = np.load(LABELS)
    base = {c: z[f"lab_{c}"] for c in CHROMS}
    rf = {c: z[f"rf_{c}"] for c in CHROMS}
    gaps = bed3(GAPS)
    genes = pd.read_csv(GENES, sep="\t").rename(columns={"Chromosome": "chrom", "Start": "start", "End": "end"})
    genes["chrom"] = "chr" + genes["chrom"].astype(str)
    fixed = {k: bed3(EPI / f) for k, f in [("me3", "K27me3_ctrl.bed"), ("ac", "K27ac_ctrl.bed"), ("k4", "K4me3_ctrl.bed"), ("atac", "ATAC_ctrl.bed")]}
    # 1. validation: rebuild with the original consensus must equal the archived labels
    orig = build(bed3(EPI / "K119ub_ctrl.bed"), base, rf, gaps, genes, fixed)
    mism = {c: int((orig[c] != base[c]).sum()) for c in CHROMS}
    print("validation mismatched bins per chromosome:", mism, flush=True)
    pd.Series(mism).to_csv(OUT / "heldout_ub_validation.tsv", sep="\t", header=["mismatched_bins"])
    if sum(mism.values()):
        raise SystemExit("rebuild does not reproduce archived labels; stop")
    libs = {n: read_peaks(D / n) for n in UB_CTRL}
    libs = {n: d[d.chrom.isin(CHROMS)] for n, d in libs.items()}
    labelsets = {"orig": base, "all": build(rule_multi_k(list(libs.values()), 2), base, rf, gaps, genes, fixed)}
    dates = sorted(set(UB_CTRL.values()))
    for d in dates:
        keep = [x for n, x in libs.items() if UB_CTRL[n] != d]
        labelsets[f"ho_{d}"] = build(rule_multi_k(keep, 2), base, rf, gaps, genes, fixed)
        print("built held-out labels for", d, "from", len(keep), "control libraries", flush=True)
    for k, labs in labelsets.items():
        print(k, "territory bins:", {c: int(sum((labs[ch] == i).sum() for ch in CHROMS)) for c, i in CODE.items()}, flush=True)
    meta = pd.read_csv(META, sep="\t", dtype=str)
    meta = meta[meta.public_name.str.startswith("H2AK119ubLate")]
    recs = []
    for _, r in meta.iterrows():
        cnt = counts_for(r.run_accession, labelsets)
        rec = {"public_name": r.public_name, "date": r.collection_date, "genotype": "mut" if "Mut" in r.public_name else "ctrl"}
        for k, v in cnt.items():
            rec.update({f"{k}_{c}": int(v[i]) for i, c in enumerate(CLASSES)})
        recs.append(rec)
        print(r.public_name, flush=True)
    rec = pd.DataFrame(recs)
    rec.to_csv(OUT / "heldout_ub_counts.tsv", sep="\t", index=False)
    rows = []
    for d in dates:
        for tag in ["orig", "all", f"ho_{d}"]:
            e = effects(rec, tag, d)
            rows.append({"date": d, "labels": tag.replace(f"_{d}", ""), **e})
    E = pd.DataFrame(rows)
    m = E.groupby("labels").mean(numeric_only=True).reset_index().assign(date="mean_over_dates")
    E = pd.concat([E, m])
    E.to_csv(OUT / "heldout_ub_effects.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(E.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
