# /data2/codex/research/reviews/opus_audit/provenance/code/ctrl3_deletion_test.py
# Binomial tests of the Bap1 floxed-interval fraction for the 2024-07-25 "ctrl-1" animal against pooled
# reference controls and pooled mutants of the same mark. Fraction = deleted / (deleted + flank) reads.
# Inputs: results/bap1_deletion_fragments.tsv (H2AK119ub fragments) and logs/bam_markers_h2az*.log (H2A.Z reads).
# Also gives the expected fraction for a heterozygous (fl/+; Cre) animal assuming the deleted-interval
# density ratio r_het = (r_ctrl + r_mut)/2. Read-only.
import pandas as pd, numpy as np, datetime
from scipy.stats import binom
LD, LF = 2759, 4782
def frac(r): return r*LD/(r*LD+LF)
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
f = pd.read_csv("results/bap1_deletion_fragments.tsv", sep="\t")
ub = f[f.public_name.str.startswith("H2AK119ubLate")]
tgt = ub[ub.public_name == "H2AK119ubLateCtrl3"].iloc[0]
c = ub[ub.public_name.str.contains("Ctrl") & (ub.public_name != "H2AK119ubLateCtrl3")]
m = ub[ub.public_name.str.contains("Mut")]
def report(name, d, n_f, cd, cf, md, mf):
    n = d + n_f
    rc = (cd/LD)/(cf/LF); rm = (md/LD)/(mf/LF); rh = (rc+rm)/2
    pc, pm, ph = frac(rc), frac(rm), frac(rh)
    print(f"{name}: target {d}/{n} (ratio {(d/LD)/(n_f/LF):.3f}); ref ctrl ratio {rc:.3f}, mut ratio {rm:.3f}, het-model ratio {rh:.3f}")
    print(f"  P(X<={d} | ctrl p={pc:.3f}) = {binom.cdf(d, n, pc):.2e};  P(X>={d} | mut p={pm:.3f}) = {binom.sf(d-1, n, pm):.2e};  two-sided-ish P under het p={ph:.3f}: cdf {binom.cdf(d,n,ph):.3f}, sf {binom.sf(d-1,n,ph):.3f}")
report("H2AK119ub fragments (LateCtrl3 = 240725 index-1 ctrl-1)", int(tgt.n_deleted), int(tgt.n_flanks),
       int(c.n_deleted.sum()), int(c.n_flanks.sum()), int(m.n_deleted.sum()), int(m.n_flanks.sum()))
# H2A.Z reads from the BAM screen (ctrl_1 = 240725 index-17 ctrl-1; ctrl_5 excluded from the reference as anomalous)
hz = {"ctrl_1": (14, 104), "ctrl_2": (12, 113), "ctrl_3": (19, 180), "ctrl_4": (13, 69)}
mz = [(0,125),(0,124),(2,82),(6,91),(0,68)]
cd = sum(v[0] for k,v in hz.items() if k!="ctrl_1"); cf = sum(v[1] for k,v in hz.items() if k!="ctrl_1")
report("H2A.Z reads (H2AZ_ctrl_1_late = 240725 index-17 ctrl-1)", 14, 104, cd, cf, sum(x for x,_ in mz), sum(y for _,y in mz))
