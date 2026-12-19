# research/reviews/opus_audit/rederive_offsets_background/verify/code/v_offsets.py
"""Date-paired mutant/control offsets of plotted-track totals (key number (a)) from the verifier's exact
float64 totals (v_track_totals.py) and, for comparison, Opus's float32 totals (p99_other_marks.tsv).
Track-to-library mapping from the verifier's 50 bp identity test (v_f3_identity.py): plotted N = public N for
H2AK119ub and H3K27ac; for H3K27me3 plotted 1<->public 2 and 2<->public 1, 3 and 4 unchanged.
Offset per date = log2(sum mut / sum ctrl) (equal n per genotype within date), then mean over dates.
Also shows what the date labels become if plotted N is assumed = public N (Opus's assumption)."""
import time
import numpy as np, pandas as pd
print("start", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str).set_index("public_name")
rows = []
for mark in ("H2AK119ub", "H3K27ac", "H3K27me3"):
    T = pd.read_csv(f"results/totals_{mark}.tsv", sep="\t")
    for r in T.itertuples():
        g = "Ctrl" if "trl" in r.track else "Mut"
        n = int(r.track.split(".")[0][-1])
        pub_num = {1: 2, 2: 1}.get(n, n) if mark == "H3K27me3" else n
        name = f"{mark}Late{g}{pub_num}"
        rows.append({"mark": mark, "track": r.track, "geno": g, "public_by_identity": name,
                     "date_by_identity": META.loc[name, "collection_date"],
                     "date_by_number": META.loc[f"{mark}Late{g}{n}", "collection_date"],
                     "exact": r.exact_readable_total, "opus32": r.opus_readable_total})
D = pd.DataFrame(rows)
D.to_csv("results/track_totals_annotated.tsv", sep="\t", index=False)
out = []
for mark, g0 in D.groupby("mark"):
    for datecol in ("date_by_identity", "date_by_number"):
        for tot in ("exact", "opus32"):
            per = {}
            for d, g in g0.groupby(datecol):
                c, m = g[g.geno == "Ctrl"], g[g.geno == "Mut"]
                assert len(c) == len(m) > 0, (mark, d)
                per[d] = np.log2(m[tot].sum() / c[tot].sum())
            for d, v in per.items():
                out.append({"mark": mark, "dating": datecol, "totals": tot, "date": d, "offset": v})
            out.append({"mark": mark, "dating": datecol, "totals": tot, "date": "mean", "offset": float(np.mean(list(per.values())))})
O = pd.DataFrame(out)
O.to_csv("results/offsets_verifier.tsv", sep="\t", index=False)
print(O.pivot_table(index=["mark", "dating", "totals"], columns="date", values="offset").round(4).to_string())
print("end", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
