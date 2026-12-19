# research/reviews/opus_audit/code_delegates_1/code/c14_sensitivity_reproduce.py
"""Audit check C14: independent reproduction (own decoding and own date-pairing code, not the delegate's
effects()) of the sensitivity numbers quoted downstream:
  silent quiet gene bodies -0.380 (lab==1 & tierN==2), me3_only - quiet by H3K27ac distance (-0.225 at 5-10 kb,
  +0.238 at >500 kb), read-filter me3_only - quiet within +-0.04, flank radius 2 kb -0.044 / 20 kb +0.068.
Inputs: the delegate's per-library code counts (sensitivity/results/counts) and public metadata."""
import glob
import numpy as np, pandas as pd
CNT = "/data2/codex/research/investigations/ub_composition/sensitivity/results/counts"
meta = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
meta = meta.set_index("run_accession")
cnt = pd.concat([pd.read_csv(p, sep="\t") for p in sorted(glob.glob(f"{CNT}/lab_SRR*.tsv.gz"))], ignore_index=True)
NDIST = 12
DN = ["in_peak", "0-0.5", "0.5-1", "1-2", "2-5", "5-10", "10-20", "20-50", "50-100", "100-200", "200-500", ">500"]


def paired(share):
    """share: Series indexed by srr. Within date: mean log2 share mut - mean log2 share ctrl; returns per-date Series."""
    d = pd.DataFrame({"l": np.log2(share)})
    d["date"] = meta.loc[d.index, "collection_date"].values
    d["g"] = np.where(meta.loc[d.index, "public_name"].str.contains("Mut"), "mut", "ctrl")
    return d.groupby(["date", "g"]).l.mean().unstack().pipe(lambda x: x.mut - x.ctrl)


def main_frame(variant):
    m = cnt[(cnt.variant == variant) & (cnt.scheme == "main")].copy()
    c = m.code.to_numpy()
    m["lab"], m["ovl"], m["dac"] = c % 8, (c // 8) % 4, (c // 32) % NDIST
    m["tierN"] = (c // (32 * NDIST)) % 6
    return m


out = []
m = main_frame("q30_dedup")
tot = m[m.lab != 7].groupby("srr")["count"].sum()
sil = m[(m.lab == 1) & (m.tierN == 2)].groupby("srr")["count"].sum() / tot
e = paired(sil); out.append(("silent quiet gene bodies (tierN 2)", e.mean(), e.round(3).tolist()))
for di in range(5, 12):
    a = m[(m.lab == 6) & (m.dac == di)].groupby("srr")["count"].sum() / tot
    b = m[m.lab.isin([0, 1]) & (m.dac == di)].groupby("srr")["count"].sum() / tot
    e = paired(a) - paired(b); out.append((f"me3_only - quiet at {DN[di]} kb", e.mean(), e.round(3).tolist()))
for v in sorted(cnt.variant.unique()):
    mv = main_frame(v)
    t = mv[mv.lab != 7].groupby("srr")["count"].sum()
    a = mv[mv.lab == 6].groupby("srr")["count"].sum() / t
    b = mv[mv.lab.isin([0, 1])].groupby("srr")["count"].sum() / t
    e = paired(a) - paired(b); out.append((f"filter {v}: me3_only - quiet", e.mean(), e.round(3).tolist()))
f = cnt[(cnt.variant == "q30_dedup") & (cnt.scheme == "flank")].copy()
for col, rad in [(f.code % 8, "2 kb"), (f.code // 8, "20 kb")]:
    f["L"] = col
    t = f[f.L != 7].groupby("srr")["count"].sum()
    a = f[f.L == 6].groupby("srr")["count"].sum() / t
    b = f[f.L.isin([0, 1])].groupby("srr")["count"].sum() / t
    e = paired(a) - paired(b); out.append((f"flank {rad}: me3_only - quiet", e.mean(), e.round(3).tolist()))
r = pd.DataFrame(out, columns=["quantity", "mean_over_dates", "per_date"])
r.to_csv("/data2/codex/research/reviews/opus_audit/code_delegates_1/results/c14_sensitivity_reproduce.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(r.round(4).to_string(index=False))
