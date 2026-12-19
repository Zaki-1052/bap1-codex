# research/reviews/opus_audit/offset_consumers/verify/code/v6_q1_p12ub.py
"""Check the auditor's side statement in OC-Q1: P12 H2AK119ub at the ED9c loss set changes sign
(-0.017 -> +0.158) after per-library rescaling to equal autosomal totals. Same route as v2 (direct bigWig
reads; own totals, chr1..chr19, no mask). Outputs ../results/v6_q1_p12ub.tsv."""
import numpy as np, pandas as pd, pyBigWig
from pathlib import Path
from datetime import datetime, timezone
HERE = Path(__file__).resolve().parents[1]
NUC = Path("/data2/codex/research/investigations/nuclear/results")
AUTO = [f"chr{i}" for i in range(1, 20)]
print("start", datetime.now(timezone.utc).isoformat(), flush=True)
loci = pd.read_csv(NUC / "etv_ac_loci.tsv.gz", sep="\t")
loci = loci[loci.clean & loci.autosomal].reset_index(drop=True)
MAN = pd.read_csv("/data2/codex/research/manifests/chromatin_tracks.tsv", sep="\t", dtype=str)
P = MAN[(MAN.stage == "P12") & (MAN.mark == "ub") & (MAN.role == "primary")]
vals, tot = {}, {}
for r in P.itertuples():
    b = pyBigWig.open(r.path)
    tot[r.track] = sum(b.stats(c, type="sum", exact=True)[0] for c in AUTO)
    vals[r.track] = np.array([b.stats(c, int(s), int(e), type="sum", exact=True)[0] or 0.0
                              for c, s, e in zip(loci.chrom, loci.start, loci.end)]) / (loci.end - loci.start).to_numpy()
    b.close()
    print(r.track, r.condition, r.batch, tot[r.track], flush=True)
V = pd.DataFrame(vals); tot = pd.Series(tot)
ctrl = P.track[P.condition == "ctrl"].tolist(); mut = P.track[P.condition == "mut"].tolist()
g = np.exp(np.log(tot).mean())
rows = []
for scale, f in [("lab", pd.Series(1.0, index=tot.index)), ("depth_lib", g / tot)]:
    for direction in ["loss", "gain"]:
        s = (loci.direction == direction).to_numpy()
        lib = np.log2((V.loc[s] * f[V.columns].to_numpy()).mean(axis=0))
        rows.append(dict(scale=scale, direction=direction, n=int(s.sum()), signal_effect=float(lib[mut].mean() - lib[ctrl].mean())))
R = pd.DataFrame(rows); print(R.to_string(), flush=True)
print("meanlog factor", float(np.log2(tot[mut]).mean() - np.log2(tot[ctrl]).mean()), flush=True)
R.to_csv(HERE / "results/v6_q1_p12ub.tsv", sep="\t", index=False, float_format="%.5f")
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
