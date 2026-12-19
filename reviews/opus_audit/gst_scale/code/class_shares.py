# research/reviews/opus_audit/gst_scale/code/class_shares.py
"""GST-MeCP2 library composition across control-defined chromatin classes (Opus O1 classes, 50 bp labels).

Tests the 'relocation from euchromatic to heterochromatic loci' wording on an explicit scale.
Each library: MAPQ>=30 unique autosomal fragments, midpoint assigned to the 50 bp class label
(labels_50bp.npz from research/investigations/ub_composition/code/composition.py: quiet_inter, quiet_genic,
flank, ub_other, active, bivalent, me3_only, unreadable). Share = class fragments / readable fragments.
Genotype effect: log2(mean mutant share / mean control share) within a collection batch (depth/share scale).
Lab percentile scale: share effect minus the batch's percentile offset relative to share (track_offsets-derived:
mean log2 mut-ctrl of sf_percentile/sf_share_q30u from size_factors.tsv).
Outputs: results/class_shares_libraries.tsv, results/class_shares_effects.tsv
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from frags import load, AUT

RES = Path(__file__).resolve().parents[1] / "results"
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
z = np.load(LABELS)
lab = {c: z[f"lab_{c}"] for c in AUT}
lib = pd.read_csv(RES / "lib_table.tsv", sep="\t", dtype={"batch": str})
rows = []
for r in lib.itertuples():
    fr = load(r.h5, minq=30, unique=True)
    cnt = np.zeros(len(CLASSES), dtype=np.int64)
    for c in AUT:
        mid = fr[c][2] // 50
        L = lab[c]
        inside = mid < L.size
        cnt += np.bincount(L[mid[inside]], minlength=len(CLASSES))[:len(CLASSES)]
        cnt[CLASSES.index("unreadable")] += int((~inside).sum())
    readable = cnt[:7].sum()
    d = dict(track=r.track, stage=r.stage, batch=r.batch, genotype=r.genotype, readable=int(readable))
    for k, c in enumerate(CLASSES[:7]):
        d[c] = cnt[k] / readable
    rows.append(d)
    print(r.track, flush=True)
L = pd.DataFrame(rows)
L.to_csv(RES / "class_shares_libraries.tsv", sep="\t", index=False)
sf = pd.read_csv(RES / "size_factors.tsv", sep="\t", dtype={"batch": str}).set_index("track")
out = []
for (stage, batch), s in L.groupby(["stage", "batch"]):
    if set(s.genotype) != {"ctrl", "mut"}:
        continue
    t = sf.loc[s.track]
    rel = np.log2(t.sf_percentile / t.sf_share_q30u)
    pct_off = rel[t.genotype == "mut"].mean() - rel[t.genotype == "ctrl"].mean()
    for c in CLASSES[:7]:
        cm, mm = s[s.genotype == "ctrl"][c], s[s.genotype == "mut"][c]
        e = np.log2(mm.mean() / cm.mean())
        per = [np.log2(m / cm.mean()) for m in mm]
        out.append(dict(stage=stage, batch=batch, cls=c, n_ctrl=len(cm), n_mut=len(mm), ctrl_share=cm.mean(),
                        mut_share=mm.mean(), log2_share_effect=e, percentile_offset_vs_share=pct_off,
                        log2_effect_lab_scale=e - pct_off,
                        mut_libs_vs_ctrl_mean=";".join(f"{x:.3f}" for x in per)))
O = pd.DataFrame(out)
O.to_csv(RES / "class_shares_effects.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(O.drop(columns=["mut_libs_vs_ctrl_mean"]).round(4).to_string())
