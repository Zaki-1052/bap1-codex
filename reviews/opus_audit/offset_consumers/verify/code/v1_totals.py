# research/reviews/opus_audit/offset_consumers/verify/code/v1_totals.py
"""Independent recomputation of per-track autosomal signal totals and mutant/control factors.

Route differs from the audited unit: the auditor summed Astra's 50 bp HDF5 repacks
(/data2/codex/work/retained/signal/*.h5). Here each original bigWig is read directly with
pyBigWig stats(type='sum', exact=True) per autosome chr1..chr19 (no mask).
Collection-date pairing for the numbered adult plotting tracks uses the public metadata
(public_name H2AK119ubLate{Ctrl,Mut}{i}, H3K27acLate.., H3K27me3Late.., ATAC{ctrl,mut}{i}),
checked here for uniqueness. Outputs: ../results/v1_totals.tsv, ../results/v1_factors.tsv.
"""
import sys, numpy as np, pandas as pd, pyBigWig
from pathlib import Path
from datetime import datetime, timezone

OUT = Path(__file__).resolve().parents[1] / "results"; OUT.mkdir(exist_ok=True)
AUTO = [f"chr{i}" for i in range(1, 20)]
print("start", datetime.now(timezone.utc).isoformat(), flush=True)
MAN = pd.read_csv("/data2/codex/research/manifests/chromatin_tracks.tsv", sep="\t", dtype=str)
MAN = MAN[(MAN.stage == "adult") & MAN.mark.isin(["ub", "ac", "me3", "atac"]) & (MAN.role == "primary")]
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
assert not META.public_name.duplicated().any()
META = META.set_index("public_name")


def total(path):
    b = pyBigWig.open(path)
    s = 0.0
    for c in AUTO:
        v = b.stats(c, type="sum", exact=True)[0]
        if v is None:
            raise ValueError(f"no data on {c} in {path}")
        s += v
    b.close()
    return s

rows = []
pub = {"ub": "H2AK119ubLate{G}{i}", "ac": "H3K27acLate{G}{i}", "me3": "H3K27me3Late{G}{i}", "atac": "ATAC{g}{i}"}
for r in MAN.itertuples():
    G = "Ctrl" if r.condition == "ctrl" else "Mut"
    name = pub[r.mark].format(G=G, g=r.condition, i=r.replicate)
    date = META.loc[name, "collection_date"] if name in META.index else ""
    t = total(r.path)
    rows.append(dict(track=r.track, mark=r.mark, condition=r.condition, replicate=r.replicate,
                     public_name=name, date=date, path=r.path, autosomal_total=t))
    print(r.track, name, date, t, flush=True)
merged = {}
for d in ["/data2/codex/repos/sdsc/bigwigs", "/data2/rs_256/hic/ref_bigwigs"]:
    for stem in ["H2AK119ub", "H3K27ac", "H3K27me3", "H3K36me3", "MeCP2", "ATAC", "H3K4me3", "H3K27me1"]:
        for cond in (["Ctrl", "Mut"] if stem != "ATAC" else ["ctrl", "mut"]):
            p = Path(d) / f"{stem}{cond}.bw"
            if not p.exists():
                continue
            t = total(str(p))
            rows.append(dict(track=f"{Path(d).name}/{p.name}", mark=stem, condition=cond.lower(), replicate="merged",
                             public_name="", date="", path=str(p), autosomal_total=t))
            print(p, t, flush=True)
T = pd.DataFrame(rows)
T.to_csv(OUT / "v1_totals.tsv", sep="\t", index=False)

fac = []
A = T[T.replicate != "merged"]
for mark, g in A.groupby("mark"):
    per = []
    for date, s in g.groupby("date"):
        c, m = s[s.condition == "ctrl"], s[s.condition == "mut"]
        if len(c) and len(m):
            o = np.log2(m.autosomal_total.mean() / c.autosomal_total.mean())
            per.append(o)
            fac.append(dict(set=mark, pair=date, n_ctrl=len(c), n_mut=len(m), log2_factor=o))
    c, m = g[g.condition == "ctrl"], g[g.condition == "mut"]
    fac.append(dict(set=mark, pair="mean_of_date_pairs", n_ctrl=len(per), n_mut=len(per), log2_factor=float(np.mean(per))))
    fac.append(dict(set=mark, pair="meanlog_unpaired", n_ctrl=len(c), n_mut=len(m),
                    log2_factor=float(np.log2(m.autosomal_total).mean() - np.log2(c.autosomal_total).mean())))
    sd = np.sqrt(np.mean([np.var(np.log2(s.autosomal_total), ddof=1) for _, s in g.groupby("condition")]))
    fac.append(dict(set=mark, pair="within_genotype_sd_log2_total", n_ctrl=len(c), n_mut=len(m), log2_factor=float(sd)))
M = T[T.replicate == "merged"].copy()
M["dir"] = M.track.str.split("/").str[0]
for (d, mark), s in M.groupby(["dir", "mark"]):
    c, m = s[s.condition == "ctrl"], s[s.condition == "mut"]
    if len(c) == 1 and len(m) == 1:
        fac.append(dict(set=f"{d}/{mark}", pair="merged_pair", n_ctrl=1, n_mut=1,
                        log2_factor=float(np.log2(m.autosomal_total.item() / c.autosomal_total.item()))))
F = pd.DataFrame(fac)
F.to_csv(OUT / "v1_factors.tsv", sep="\t", index=False, float_format="%.5f")
print(F.to_string(), flush=True)
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
