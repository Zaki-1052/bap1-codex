# research/reviews/opus_audit/code_delegates_2/code/readme_numbers.py
"""Derive every summary number quoted in this folder's README from the saved result tables (no hand-typed values).

Reads results/*.tsv written by the other scripts in code/ and prints labelled values; also writes
results/readme_numbers.tsv. Includes date-level and library-level intervals for the two disputed claims.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

R = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2/results")
out = []


def put(k, v):
    out.append(dict(item=k, value=v))
    print(f"{k}: {v}")


# identity checks
I = pd.read_csv(R / "identity_checks.tsv", sep="\t", dtype=str)
I["ok"] = I.ok == "True"
put("identity rows total", len(I))
put("identity rows failing", int((~I.ok).sum()))
put("manifest rows with SRR", int((I.srr.fillna("") != "").sum() - I.source.isin(["align_records", "expansion_libraries.tsv", "pilot_libraries.tsv", "qname_prefixes"]).sum()))
put("manifest rows without public record (RING1B)", int((I.check == "no public record (lab-only)").sum()))
put("spike library rows", int(I.source.isin(["expansion_libraries.tsv", "pilot_libraries.tsv"]).sum()))
put("sha256 rows", int(I.check.str.startswith("sha256").sum()))
put("qname rows", int((I.source == "qname_prefixes").sum()))

# recount vs original
C = pd.read_csv(R / "recount_vs_original.tsv", sep="\t")
put("other_assays compared values", len(C))
put("other_assays max abs diff", f"{C.absdiff.max():.2e}")

# same-date control replicates: adult H2AK119ub me3_only - quiet
N = pd.read_csv(R / "null_pairs.tsv", sep="\t")
h = N[(N.assay == "H2AK119ub_adult_reference") & (N.kind.str.startswith("same label"))]
d = (h["raw::me3_only"] - h["raw::quiet"]).abs()
put("adult H2AK119ub same-date same-label |me3_only - quiet| range", f"{d.min():.3f}-{d.max():.3f}")
for kind in ["same label (ctrl)", "same label (mut)"]:
    x = h[h.kind == kind]
    put(f"adult H2AK119ub {kind} |me3_only - quiet| by date",
        "; ".join(f"{a}: {abs(v):.3f}" for a, v in zip(x.date, x["raw::me3_only"] - x["raw::quiet"]))[:200])
m = N[(N.assay == "H3K27me3_adult") & (N.kind == "same label (mut)")]["raw::me3_only"].abs().max()
put("adult H3K27me3 same-date mutant |raw domain share| difference", f"{m:.3f}")

# mean |adj| in same-label comparisons
S = pd.read_csv(R / "null_pairs_abs_summary.tsv", sep="\t")
S = S[S.kind.str.startswith("same label")]
adjcols = [c for c in S.columns if c.startswith("adj::")]
vals = S[adjcols].to_numpy().ravel()
vals = vals[np.isfinite(vals)]
put("same-label mean |adj| range over assays and cells", f"{vals.min():.3f}-{vals.max():.3f}")
rc = S[S.assay == "RING1B_adult"][adjcols].to_numpy().ravel()
rc = rc[np.isfinite(rc)]
put("RING1B ctrl/ctrl and mut/mut mean |adj| range", f"{rc.min():.3f}-{rc.max():.3f}")

# overlay basis
P = pd.read_csv(R / "pairing_sensitivity.tsv", sep="\t")
o = P[P.original_pairing]
for a, g in o.groupby("assay"):
    for k in ["ov_up", "ov_down"]:
        x = g[g.quantity == k].adj_mean.iloc[0]; y = g[g.quantity == f"{k}_readable"].adj_mean.iloc[0]
        put(f"overlay basis {a} {k} adj mixed -> readable", f"{x:+.3f} -> {y:+.3f} (diff {y - x:+.3f})")
        xr = g[g.quantity == k].raw_mean.iloc[0]; yr = g[g.quantity == f"{k}_readable"].raw_mean.iloc[0]
        put(f"overlay basis {a} {k} raw mixed -> readable", f"{xr:+.4f} -> {yr:+.4f}")

# spike variants relative to primary
Sp = pd.read_csv(R / "spike_recount_libraries.tsv", sep="\t")
for v in ["mapq0", "nomask", "margin0", "strict_no_mm10"]:
    r = 100 * (Sp[v] / Sp.primary - 1)
    put(f"spike {v} relative to primary, %", f"{r.min():.2f} to {r.max():.2f}")

# disputed intervals: date level vs library level
L = pd.read_csv(R / "library_level_all.tsv", sep="\t")
cells = pd.read_csv(R / "recount_cells.tsv", sep="\t", dtype={"date": str})
CLS7 = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]; OV = ["none", "up", "down", "invariant"]
tot = sum(cells[f"n_{c}__{o}"] for c in CLS7 for o in OV)
cells["me3"] = sum(cells[f"n_me3_only__{o}"] for o in OV) / tot
cells["quiet"] = sum(cells[f"n_{c}__{o}"] for c in ["quiet_inter", "quiet_genic"] for o in OV) / tot
for a, q, f in [("H3K27me3_adult", "share me3_only", lambda g: np.log2(g.me3)),
                ("H3K27me3_adult", "me3_only - quiet", lambda g: np.log2(g.me3 / g.quiet)),
                ("H2AK119ub_adult_reference", "me3_only - quiet", lambda g: np.log2(g.me3 / g.quiet))]:
    g = cells[cells.assay == a].copy()
    g["y"] = f(g)
    dd = [g[(g.date == dt) & (g.genotype == "mut")].y.mean() - g[(g.date == dt) & (g.genotype == "ctrl")].y.mean()
          for dt in sorted(g.date.unique())]
    dd = np.array(dd); n = len(dd); hw = stats.t.ppf(0.975, n - 1) * dd.std(ddof=1) / np.sqrt(n)
    put(f"{a} {q} date-level: values", ",".join(f"{v:+.3f}" for v in dd))
    put(f"{a} {q} date-level mean [t({n - 1}) 95%]", f"{dd.mean():+.3f} [{dd.mean() - hw:+.3f}, {dd.mean() + hw:+.3f}]")
    row = L[(L.assay == a) & (L.subset == "all") & (L.quantity == q)].iloc[0]
    put(f"{a} {q} library-level [t({int(row.df)}) 95%]", f"{row.estimate:+.3f} [{row.lo:+.3f}, {row.hi:+.3f}]")

pd.DataFrame(out).to_csv(R / "readme_numbers.tsv", sep="\t", index=False)

# Opus half files versus full files (fragment_copies.tsv) and orientation bias (half_fragments_orientation_bias.tsv)
F = pd.read_csv(R / "fragment_copies.tsv", sep="\t")
F["row_frac"] = F.rows_opus / F.rows_other
F["unique_frac"] = F.unique_opus / F.unique_other
put("opus half files: rows / full rows", f"{F.row_frac.min():.4f}-{F.row_frac.max():.4f}")
put("opus half files: unique / full unique", f"{F.unique_frac.min():.4f}-{F.unique_frac.max():.4f}")
B = pd.read_csv(R / "half_fragments_orientation_bias.tsv", sep="\t")
cl = [c for c in ["quiet", "me3_only", "active", "ov_up", "ov_down"] if c in B.columns]
put("orientation bias |log2 fwd/rev| max over classes and overlays", f"{B[cl].abs().to_numpy().max():.4f}")
put("orientation bias |log2 fwd/rev| max Hox", f"{B['hox'].abs().max():.4f}")
H = pd.read_csv(R / "half_fragments_effects.tsv", sep="\t")
keys = ["quiet", "me3_only", "active", "ov_up", "ov_down", "hox"]
full = H[H.version == "full"].set_index(["assay", "pair"])[keys]
half = H[H.version == "opus TLEN>0 file"].set_index(["assay", "pair"])[keys]
put("opus half vs full: max |pair effect difference|", f"{(half - full).abs().to_numpy().max():.4f}")
mdiff = (half.groupby(level=0).mean() - full.groupby(level=0).mean()).abs()
put("opus half vs full: max |mean effect difference|", f"{mdiff.to_numpy().max():.4f}")
pd.DataFrame(out).to_csv(R / "readme_numbers.tsv", sep="\t", index=False)
