# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v4_shape.py
# Scale-free check on AC2 using only the lab tables: any global normalization shifts every Fold by
# the same constant. Re-centre Fold at its median (or mode) and ask whether large gains still
# outnumber large losses. A tail asymmetry that survives re-centring is not a normalization artefact.
import numpy as np, pandas as pd
FULL = "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt"
SUMX = "/data2/rs_256/hic/cool/cooltools/mark_saddle/diffbind_rep/summit_diffbind/ATAC_all_annotated.xlsx"
tabs = {"full-peak": pd.read_csv(FULL, sep="\t", usecols=["Peak_Chr", "Conc", "Fold", "FDR"]),
        "summit": pd.read_excel(SUMX, sheet_name=0, usecols=["seqnames", "Conc", "Fold", "FDR"])}
for name, d in tabs.items():
    f = d.Fold.to_numpy()
    med = np.median(f)
    h, e = np.histogram(f, bins=np.arange(-3, 3, 0.02)); mode = e[h.argmax()] + 0.01
    # median of the central 50% by Conc (well-measured peaks)
    hi = d.Conc > d.Conc.quantile(0.5)
    medhi = np.median(f[hi])
    print(f"== {name}: n={len(f)} median Fold={med:+.4f} mode={mode:+.3f} median(Conc>median)={medhi:+.4f}")
    for c_lab, c in [("raw", 0.0), ("median-centred", med), ("mode-centred", mode)]:
        g = f - c
        out = []
        for t in (0.5, 0.75, 1.0, 1.5):
            up, dn = (g > t).sum(), (g < -t).sum()
            out.append(f"|x|>{t}: {up} up / {dn} down (up share {up/(up+dn):.3f})")
        print(f"  {c_lab:15s} " + "; ".join(out))
    # among FDR<0.05 calls, after median-centring
    s = d.FDR < 0.05
    g = f[s] - med
    print(f"  FDR<0.05 calls: {s.sum()}; up share raw {(f[s]>0).mean():.3f}; after median-centring {(g>0).mean():.3f}; "
          f"after centring and |x|>0.5 up {(g>0.5).sum()} down {(g<-0.5).sum()}")
    q = np.quantile(f - med, [0.01, 0.05, 0.25, 0.75, 0.95, 0.99])
    print("  quantiles of median-centred Fold (1,5,25,75,95,99%):", np.round(q, 3).tolist())
