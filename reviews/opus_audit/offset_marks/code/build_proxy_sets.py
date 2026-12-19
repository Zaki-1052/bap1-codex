# research/reviews/opus_audit/offset_marks/code/build_proxy_sets.py
"""Single-file Ctrl/Mut proxy pairs used by lab and Astra scripts (repos/sdsc/bigwigs, identical copies in
repos/mariner_hi-c/peaks/bws and /data2/rs_256/hic/ref_bigwigs; H2Az only in ref_bigwigs).
Identity of each file: results/md5_copies.tsv and results/proxy_identity.tsv."""
import sys
import pandas as pd
R = "/data2/codex/repos/sdsc/bigwigs/"
pairs = {"proxy_ub": ("H2AK119ubCtrl.bw", "H2AK119ubMut.bw"), "proxy_ac": ("H3K27acCtrl.bw", "H3K27acMut.bw"),
         "proxy_me3": ("H3K27me3Ctrl.bw", "H3K27me3Mut.bw"), "proxy_k36me3": ("H3K36me3Ctrl.bw", "H3K36me3Mut.bw"),
         "proxy_mecp2": ("MeCP2Ctrl.bw", "MeCP2Mut.bw"), "proxy_atac": ("ATACctrl.bw", "ATACmut.bw"),
         "proxy_k27me1": ("H3K27me1Ctrl.bw", "H3K27me1Mut.bw"), "proxy_k4": ("H3K4me3Ctrl.bw", "H3K4me3Mut.bw")}
rows = []
for sid, (c, m) in pairs.items():
    for cond, f in (("ctrl", c), ("mut", m)):
        rows.append(dict(set_id=sid, stage="adult", mark=sid[6:], condition=cond, track=f"{sid}_{cond}", replicate="1",
                         role="proxy", batch="pooled", batch_source="single file", batch_sensitivity="", path=R + f,
                         base_path="", source="sdsc_proxy"))
for cond in ("Ctrl", "Mut"):
    rows.append(dict(set_id="proxy_z", stage="adult", mark="z", condition=cond.lower(), track=f"proxy_z_{cond.lower()}",
                     replicate="1", role="proxy", batch="pooled", batch_source="single file", batch_sensitivity="",
                     path=f"/data2/rs_256/hic/ref_bigwigs/H2Az{cond}.bw", base_path="", source="ref_bigwigs_proxy"))
pd.DataFrame(rows).to_csv(sys.argv[1], sep="\t", index=False)
