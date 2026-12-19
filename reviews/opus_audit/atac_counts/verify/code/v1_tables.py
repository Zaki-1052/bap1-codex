# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v1_tables.py
# Independent verifier check (unit atac_counts): recount the full-peak and summit DiffBind
# tables, the 4K/4L BEDs and deepTools matrix rows, and the S6D promoter shares.
# Written without reading the auditor's provenance.py / annotation_s6d.py.
import gzip, json, sys
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

FULL = "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt"
FULLX = "/data2/rs_256/hic/cool/paper/reference/diffbind/fullpeak_diffbind/adult_ATAC_annotated.xlsx"
SUMX = "/data2/rs_256/hic/cool/cooltools/mark_saddle/diffbind_rep/summit_diffbind/ATAC_all_annotated.xlsx"
UP = "/data/rs_256/genomewide_plots/ATAC_up.bed"
DN = "/data/rs_256/genomewide_plots/ATAC_down.bed"
HM = "/data/rs_256/genomewide_plots/heatmap_outputs/"
MATS = ["matrix_bullardaddis_h2ak119ub_atac_up.gz", "matrix_bullardaddis_blues_h2ak119ub_atac_up.gz",
        "matrix_bullardaddis_blue_h2ak119ub_atac_down.gz", "matrix_bullardaddis_blues_h2ak119ub_atac_down.gz"]

def summarize(d, label):
    sig = d.FDR < 0.05
    up = sig & (d.Fold > 0); dn = sig & (d.Fold < 0)
    n = len(d)
    print(f"{label}: rows={n} sig={sig.sum()} up={up.sum()} ({100*up.sum()/n:.3f}%) down={dn.sum()} ({100*dn.sum()/n:.3f}%) "
          f"sig_le={ (d.FDR<=0.05).sum() } upshare={up.sum()/sig.sum():.4f}")
    return sig, up, dn

full = pd.read_csv(FULL, sep="\t")
sigF, upF, dnF = summarize(full, "full-peak txt")
pw = full.Peak_End - full.Peak_Start + 1
print("full-peak width column equals end-start+1:", bool((pw == full.width).all()),
      " min width:", full.width.min(), " width<150:", int((full.width < 150).sum()))
auto = ~full.Peak_Chr.isin(["chrX", "chrY"])
summarize(full[auto], "full-peak txt, autosomes")
# alternative denominators for the "6%"
for lab, den in [("all rows", len(full)), ("autosomes", auto.sum())]:
    print(f"down/{lab} = {dnF.sum()}/{den} = {100*dnF.sum()/den:.3f}%")

fx = pd.read_excel(FULLX, sheet_name=0)
summarize(fx, "full-peak annotated xlsx sheet0")

sx = pd.ExcelFile(SUMX)
s0 = sx.parse(sx.sheet_names[0])
sigS, upS, dnS = summarize(s0, "summit xlsx sheet0")
print("summit width unique:", s0.width.unique()[:5])
for sh in sx.sheet_names[1:]:
    print("summit sheet", sh, "rows", len(sx.parse(sh, usecols=[0])))

def keys(df, c, s, e):
    return set(zip(df[c].astype(str), df[s].astype(int), df[e].astype(int)))

upbed = pd.read_csv(UP, sep="\t", header=None, usecols=[0, 1, 2])
dnbed = pd.read_csv(DN, sep="\t", header=None, usecols=[0, 1, 2])
print("BED rows up/down:", len(upbed), len(dnbed), " BED widths:", (upbed[2]-upbed[1]).unique()[:3])
kUp, kDn = keys(upbed, 0, 1, 2), keys(dnbed, 0, 1, 2)
sUp = keys(s0[upS], "seqnames", "start", "end"); sDn = keys(s0[dnS], "seqnames", "start", "end")
print("BED up == summit-run up windows (start,end as written):", kUp == sUp, len(kUp & sUp))
print("BED down == summit-run down windows:", kDn == sDn, len(kDn & sDn))
# Full-peak summit windows: try several conventions for the start
for shift in (0, -1, +1):
    fu = set(zip(full.Summit_Chr[upF], full.Summit_Start[upF] + shift, full.Summit_End[upF] + shift))
    fd = set(zip(full.Summit_Chr[dnF], full.Summit_Start[dnF] + shift, full.Summit_End[dnF] + shift))
    print(f"shift {shift:+d}: BED up identical to full-peak up summit windows {len(kUp & fu)}/{len(kUp)}; "
          f"down {len(kDn & fd)}/{len(kDn)}")
# also: any full-peak summit window (all rows, either significance) within 1 bp
allF = {}
for c, s, e in zip(full.Summit_Chr, full.Summit_Start, full.Summit_End):
    allF.setdefault(c, set()).add(s)
near = sum(1 for c, s, e in kUp if any((s + d) in allF.get(c, ()) for d in (-1, 0, 1)))
print("BED up windows with a full-peak summit window start within 1 bp (any row):", near, "/", len(kUp))

for m in MATS:
    with gzip.open(HM + m, "rt") as fh:
        hdr = fh.readline()
        rows = [l.split("\t", 6)[:3] for l in fh]
    meta = json.loads(hdr[1:])
    ks = set((r[0], int(r[1]), int(r[2])) for r in rows)
    ref = kUp if "_up" in m else kDn
    print(f"{m}: rows={len(rows)} group_boundaries={meta.get('group_boundaries')} identical_to_BED={ks == ref} overlap={len(ks & ref)}")

# S6D: promoter shares from the lab's own annotation column in the full-peak annotated xlsx
ann = fx.annotation.astype(str)
cls = np.select([ann.str.startswith("Promoter"), ann.str.startswith("Intron"), ann.str.startswith("Distal"),
                 ann.str.startswith("Exon"), ann.str.contains("UTR")],
                ["Promoter", "Intron", "Distal", "Exon", "UTR"], "Other")
sigX = fx.FDR < 0.05
grp = np.where(sigX & (fx.Fold > 0), "up", np.where(sigX & (fx.Fold < 0), "down", "ns"))
tab = pd.crosstab(grp, cls)
print(tab)
print((tab.div(tab.sum(1), axis=0) * 100).round(2))
def ft(a, b, col):
    pa = tab.loc[a, col].sum() if isinstance(col, list) else tab.loc[a, col]
    pb = tab.loc[b, col].sum() if isinstance(col, list) else tab.loc[b, col]
    na, nb = tab.loc[a].sum(), tab.loc[b].sum()
    o, p = fisher_exact([[pa, na - pa], [pb, nb - pb]])
    print(f"{a} vs {b} {col}: {pa}/{na}={pa/na:.4f} vs {pb}/{nb}={pb/nb:.4f}; OR={o:.3f} p={p:.3g}")
ft("up", "ns", "Promoter"); ft("up", "down", "Promoter"); ft("down", "ns", ["Intron", "Distal"])
ft("up", "ns", ["Intron", "Distal"])
