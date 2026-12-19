# research/reviews/opus_audit/offset_marks/code/signature_checks.py
"""Membership-independent signatures of how a track was made (one chromosome, chr19).

1. 2-decimal grid: the lab percentile scripts write round(score / nf, 2), so every value of an rnorm output
   is a multiple of 0.01 (to float32 precision). Fraction of non-zero interval values within 1e-3 of the grid.
   A bamCoverage RPKM track is on the grid only if 1/(N' x 0.05 / 1e6) happens to be, which is rare.
2. Integer-multiple test: a bamCoverage RPKM track (no extension) has values = integer counts x v_min with
   v_min = 1e6 / (N' x 0.05). Fraction of non-zero values within 1e-3 of an integer multiple of the minimum,
   and the implied N'.
Run on every plotted and base track in sets.tsv, sets_proxy.tsv (and the adult GST/CTCF plotted tracks are
already in sets.tsv)."""
import sys
import numpy as np, pandas as pd, pyBigWig

rows = []
for f in sys.argv[2:]:
    S = pd.read_csv(f, sep="\t", dtype=str).fillna("")
    for _, r in S.iterrows():
        for layer, p in (("plotted", r.path), ("base", r.base_path)):
            if not p:
                continue
            bw = pyBigWig.open(p)
            v = np.asarray(bw.intervals("chr19"), dtype=np.float64)[:, 2]
            v = v[v > 0]
            grid = np.mean(np.abs(v * 100 - np.round(v * 100)) < 1e-3)
            vmin = v.min()
            intm = np.mean(np.abs(v / vmin - np.round(v / vmin)) < 1e-3)
            rows.append(dict(set_id=r.set_id, track=r.track, layer=layer, path=p, n_values=v.size,
                             frac_on_0p01_grid=grid, v_min=vmin, frac_integer_multiple_of_vmin=intm,
                             implied_N_if_RPKM=1e6 / (0.05 * vmin)))
    print(f, "done", flush=True)
D = pd.DataFrame(rows).drop_duplicates(["track", "layer", "path"])
D.to_csv(sys.argv[1], sep="\t", index=False)
D["kind"] = np.where(D.frac_on_0p01_grid > 0.99, "rnorm-like (2-dp grid)",
                     np.where(D.frac_integer_multiple_of_vmin > 0.99, "RPKM-like (integer x v_min)", "neither"))
pd.set_option("display.width", 250)
print(D.groupby(["layer", "kind"]).size().to_string())
print(D[D.kind == "neither"][["set_id", "track", "layer", "frac_on_0p01_grid", "frac_integer_multiple_of_vmin", "v_min"]].round(4).to_string(index=False))
print(D[(D.layer == "plotted") & (D.kind != "rnorm-like (2-dp grid)")][["set_id", "track", "frac_on_0p01_grid", "frac_integer_multiple_of_vmin"]].round(4).to_string(index=False))
