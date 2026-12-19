# research/reviews/opus_audit/code_delegates_1/code/c12_quiet_runs.py
"""Audit check C12 (specific README null description): count runs of readable quiet (class 0/1, not Cre or
blacklist) bins uninterrupted by any other bin, and their mean length, versus the README's '1.9 million
readable runs averaging about 490 bp'; and runs of quiet-or-unreadable bins (run_meta quiet_runs_q01 = 31,096)."""
import numpy as np, pandas as pd
BIN = 50
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
excl_files = ["/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed", "/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed"]
ex = pd.concat([pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], comment="#") for p in excl_files])
nrun_q, len_q, nrun_qu = 0, 0, 0
for i in range(1, 20):
    c = f"chr{i}"; lab = z[f"lab_{c}"]
    e = np.zeros(lab.size, bool)
    for s, t in zip(ex[ex[0] == c][1], ex[ex[0] == c][2]):
        e[s // BIN:(t - 1) // BIN + 1] = True
    q = ((lab == 0) | (lab == 1)) & ~e
    qu = q | ((lab == 7) & ~e)
    st = q & np.concatenate([[True], ~q[:-1]])
    nrun_q += int(st.sum()); len_q += int(q.sum())
    stu = qu & np.concatenate([[True], ~qu[:-1]])
    # runs of quiet-or-unreadable that contain at least one quiet bin
    rid = np.cumsum(stu) * qu
    nrun_qu += len(np.unique(rid[q]))
print(f"readable quiet runs (uninterrupted): {nrun_q:,}, mean length {len_q / nrun_q * BIN:.0f} bp")
print(f"quiet-or-unreadable runs containing quiet bins: {nrun_qu:,} (run_meta quiet_runs_q01 = 31,096)")
