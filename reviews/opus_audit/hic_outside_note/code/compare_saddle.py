# research/reviews/opus_audit/hic_outside_note/code/compare_saddle.py
"""Compare the independent saddle replay (saddle_replay.py) with the lab's Fig 4D/4E table and source CSVs.
Usage: python compare_saddle.py <replay_dir> <out_tsv>"""
import sys

import numpy as np
import pandas as pd

RD, OUT = sys.argv[1], sys.argv[2]
BASE = "/data2/rs_256/hic/cool/cooltools/mark_saddle/blacklist_masked"
rows = []
for tp in ("adult", "P13"):
    for suf, src in (("", "self_association_scores_25kb_corner10.csv"), ("_corner8", "self_association_scores_25kb.csv")):
        try:
            mine = pd.read_csv(f"{RD}/replay_scores_{tp}{suf}.tsv", sep="\t")
        except FileNotFoundError:
            continue
        lab = pd.read_csv(f"{BASE}/{tp}/{src}")
        for _, r in lab.iterrows():
            for regime, col in (("trans", "trans"), ("longcis", "longcis_smoothed")):
                if r["regime"] != regime:
                    continue
                m = mine[(mine.mark == r["mark"]) & (mine.partition == r["partition"])]
                sc = float(m[m.cond == "ctrl"][col].iloc[0]); sm = float(m[m.cond == "mut"][col].iloc[0])
                rows.append(dict(timepoint=tp, corner="10%" if suf == "" else "20%", mark=r["mark"], regime=regime,
                                 partition=r["partition"], lab_score_ctrl=r["score_ctrl"], replay_score_ctrl=sc,
                                 lab_score_mut=r["score_mut"], replay_score_mut=sm,
                                 lab_log2=r["log2_mut_over_ctrl"], replay_log2=np.log2(sm / sc),
                                 diff_log2=np.log2(sm / sc) - r["log2_mut_over_ctrl"],
                                 rel_diff_ctrl=sc / r["score_ctrl"] - 1, rel_diff_mut=sm / r["score_mut"] - 1,
                                 lab_jk_seg_se=r["jk_seg_se"]))
d = pd.DataFrame(rows)
d.to_csv(OUT, sep="\t", index=False)
pd.set_option("display.width", 250)
print(d.round(4).to_string(index=False))
for (tp, cn), g in d.groupby(["timepoint", "corner"]):
    print(f"{tp} {cn}: n={len(g)} max|diff log2|={g.diff_log2.abs().max():.4f}  "
          f"rel diff ctrl range [{g.rel_diff_ctrl.min():+.4f},{g.rel_diff_ctrl.max():+.4f}]  "
          f"mut [{g.rel_diff_mut.min():+.4f},{g.rel_diff_mut.max():+.4f}]")
