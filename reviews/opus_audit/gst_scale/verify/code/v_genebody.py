# research/reviews/opus_audit/gst_scale/verify/code/v_genebody.py
"""Independent depth-scale gene-body contrasts (GS1) from samtools bedcov read counts (v_bedcov.sh).

share_g = reads(MAPQ>=30) overlapping gene g / library's MAPQ>=30 autosomal reads. (Reads, not fragments; no
endpoint dedup; no proper-pair filter; differs from the auditor's unique-fragment midpoint counting.)
Per batch: gene-wise log2(mean share mut / mean share ctrl); median over genes and fraction < 0.
Noise floor: same-genotype contrasts within a batch (1 v 1 in 250724; all 1 v 1 pairs and all 2 v 2 splits within
250917 controls and within 250917 mutants), compared with 1 v 1 and 2 v 2 genotype contrasts in 250917.
Also the bigWig gene-body means (v_bigwig.py) for pooled, rnorm and norm (RPKM) tracks.
Outputs: verify/results/v_genebody_summary.tsv, v_genebody_noise.tsv
"""
from pathlib import Path
from itertools import combinations
import numpy as np, pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale_verify")
lib = pd.read_csv("/data2/codex/research/reviews/opus_audit/gst_scale/results/lib_table.tsv", sep="\t", dtype={"batch": str})
ad = lib[lib.stage == "adult"].copy()
genes = pd.read_csv(SCR / "genes.bed", sep="\t", header=None, names=["chr", "start", "end", "gene", "meth"])

share = {}
for t in ad.track:
    b = pd.read_csv(SCR / f"bedcov_{t}.tsv", sep="\t", header=None)
    assert len(b) == len(genes) and (b[3].to_numpy() == genes.gene.to_numpy()).all() and \
        (b[1].to_numpy() == genes.start.to_numpy()).all(), t
    tot = float(pd.read_csv(SCR / f"total_{t}.tsv", sep="\t", header=None)[1].iloc[0])
    share[t] = b[b.columns[-1]].to_numpy(float) / tot
S = pd.DataFrame(share)

bwv = {}
for f in SCR.glob("bw_*.npy"):
    bwv[f.stem[3:]] = np.load(f)
BW = pd.DataFrame(bwv)
print("bigwig gene vectors:", len(bwv))


def contrast(M, A, B):
    """median over genes of log2(mean(B cols) / mean(A cols)), fraction < 0, n finite"""
    a = M[list(A)].mean(axis=1).to_numpy(); b = M[list(B)].mean(axis=1).to_numpy()
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.log2(b / a)
    r = r[np.isfinite(r)]
    return float(np.median(r)), float((r < 0).mean()), int(r.size)


rows = []
for batch, s in ad.groupby("batch"):
    c = s[s.genotype == "ctrl"].track; m = s[s.genotype == "mut"].track
    med, fn, n = contrast(S, c, m)
    rows.append(dict(scale="share_reads_bedcov", pool=batch, median=med, frac_neg=fn, n_genes=n))
    for kind in ("norm", "rnorm"):
        cc = [f"{t}__{kind}" for t in c]; mm = [f"{t}__{kind}" for t in m]
        if all(x in BW for x in cc + mm):
            med, fn, n = contrast(BW, cc, mm)
            rows.append(dict(scale=f"bigwig_{kind}", pool=batch, median=med, frac_neg=fn, n_genes=n))
for label, s in (("8v8_all_adult", ad), ("7v7_diffbind14", ad[ad.batch != "260404"])):
    c = s[s.genotype == "ctrl"].track; m = s[s.genotype == "mut"].track
    med, fn, n = contrast(S, c, m)
    rows.append(dict(scale="share_reads_bedcov", pool=label, median=med, frac_neg=fn, n_genes=n))
    for kind in ("norm", "rnorm"):
        cc = [f"{t}__{kind}" for t in c]; mm = [f"{t}__{kind}" for t in m]
        if all(x in BW for x in cc + mm):
            med, fn, n = contrast(BW, cc, mm)
            rows.append(dict(scale=f"bigwig_{kind}", pool=label, median=med, frac_neg=fn, n_genes=n))
if "pooled_ctrl" in BW and "pooled_mut" in BW:
    med, fn, n = contrast(BW, ["pooled_ctrl"], ["pooled_mut"])
    rows.append(dict(scale="bigwig_pooled_MeCP2Ctrl_Mut", pool="pooled", median=med, frac_neg=fn, n_genes=n))
R = pd.DataFrame(rows)
R.to_csv(OUT / "v_genebody_summary.tsv", sep="\t", index=False)
print(R.round(4).to_string())

# noise floor
nrows = []
b724 = ad[ad.batch == "250724"]
for g in ("ctrl", "mut"):
    t = list(b724[b724.genotype == g].track)
    med, fn, n = contrast(S, [t[0]], [t[1]])
    nrows.append(dict(batch="250724", kind=f"same_genotype_{g}_1v1", A=t[0], B=t[1], median=med, frac_neg=fn))
for c in b724[b724.genotype == "ctrl"].track:
    for m in b724[b724.genotype == "mut"].track:
        med, fn, n = contrast(S, [c], [m])
        nrows.append(dict(batch="250724", kind="genotype_1v1", A=c, B=m, median=med, frac_neg=fn))
b917 = ad[ad.batch == "250917"]
for g in ("ctrl", "mut"):
    t = list(b917[b917.genotype == g].track)
    for a, b in combinations(t, 2):
        med, fn, n = contrast(S, [a], [b])
        nrows.append(dict(batch="250917", kind=f"same_genotype_{g}_1v1", A=a, B=b, median=med, frac_neg=fn))
    for four in combinations(t, 4):
        for pair in combinations(four, 2):
            if four[0] not in pair:
                continue
            other = tuple(x for x in four if x not in pair)
            med, fn, n = contrast(S, list(pair), list(other))
            nrows.append(dict(batch="250917", kind=f"same_genotype_{g}_2v2", A="+".join(pair), B="+".join(other), median=med, frac_neg=fn))
c917 = list(b917[b917.genotype == "ctrl"].track); m917 = list(b917[b917.genotype == "mut"].track)
for c in c917:
    for m in m917:
        med, fn, n = contrast(S, [c], [m])
        nrows.append(dict(batch="250917", kind="genotype_1v1", A=c, B=m, median=med, frac_neg=fn))
for cp in combinations(c917, 2):
    for mp in combinations(m917, 2):
        med, fn, n = contrast(S, list(cp), list(mp))
        nrows.append(dict(batch="250917", kind="genotype_2v2", A="+".join(cp), B="+".join(mp), median=med, frac_neg=fn))
N = pd.DataFrame(nrows)
N.to_csv(OUT / "v_genebody_noise.tsv", sep="\t", index=False)
summ = N.groupby(["batch", "kind"]).median_.agg if False else N.groupby(["batch", "kind"])["median"].agg(
    ["count", "min", "median", "max", lambda x: np.abs(x).max()])
print(summ.round(4).to_string())
print(N[N.batch == "250724"].round(4).to_string())
