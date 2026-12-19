# research/reviews/opus_audit/code_delegates_1/code/c10_hoxb_window.py
"""Audit check C10 (specific.py HOX): the HoxB window chr11:96,200,000-96,400,000 excludes Hoxb13
(GENCODE vM25 chr11:96,194,315-96,197,446). Recompute the HoxB me3-peak-bin log2 share ratio and its
excess over the global quiet shift (q01, Cre+blacklist excluded; from specific/results/date_shifts.tsv)
for the original window and for chr11:96,150,000-96,400,000. Pooled within genotype within date,
denominators = pooled readable totals (run_meta.json), as in specific.py hox_tables."""
import json
import numpy as np, pandas as pd
BIN = 50
LIBS = {"Mut1": ("SRR37101568", "mut", "2023-09-27"), "Ctrl1": ("SRR37101575", "ctrl", "2023-09-27"),
        "Mut2": ("SRR37101567", "mut", "2024-01-03"), "Ctrl2": ("SRR37101574", "ctrl", "2024-01-03"),
        "Mut3": ("SRR37101566", "mut", "2024-07-25"), "Mut4": ("SRR37101565", "mut", "2024-07-25"),
        "Ctrl3": ("SRR37101573", "ctrl", "2024-07-25"), "Ctrl4": ("SRR37101572", "ctrl", "2024-07-25"),
        "Mut5": ("SRR37101564", "mut", "2025-05-14"), "Mut6": ("SRR37101563", "mut", "2025-05-14"),
        "Ctrl5": ("SRR37101570", "ctrl", "2025-05-14"), "Ctrl6": ("SRR37101569", "ctrl", "2025-05-14")}
DATES = ["2023-09-27", "2024-01-03", "2024-07-25", "2025-05-14"]
RES = "/data2/codex/research/investigations/ub_composition/specific/results"
meta = json.load(open(f"{RES}/run_meta.json"))
sh = pd.read_csv(f"{RES}/date_shifts.tsv", sep="\t").set_index("date").q01_shift
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
lab = z["lab_chr11"]
me3 = pd.read_csv("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27me3_ctrl.bed", sep="\t", header=None, usecols=[0, 1, 2])
me3 = me3[me3[0] == "chr11"]
inpk = np.zeros(lab.size, bool)
for s, e in zip(me3[1], me3[2]):
    inpk[s // BIN:(e - 1) // BIN + 1] = True
cnt = {n: np.load(f"/data2/codex/work/scratch/opus/specific/bins/{srr}.npz")["chr11"] for n, (srr, g, d) in LIBS.items()}
for s0, e0 in [(96_200_000, 96_400_000), (96_150_000, 96_400_000)]:
    idx = np.arange(s0 // BIN, (e0 - 1) // BIN + 1)
    m = inpk[idx] & (lab[idx] != 7)
    out = []
    for d in DATES:
        mm = sum(int(cnt[n][idx][m].sum()) for n, (srr, g, dd) in LIBS.items() if g == "mut" and dd == d)
        cc = sum(int(cnt[n][idx][m].sum()) for n, (srr, g, dd) in LIBS.items() if g == "ctrl" and dd == d)
        lr = np.log2((mm / meta["pooled_readable"][f"mut_{d}"]) / (cc / meta["pooled_readable"][f"ctrl_{d}"]))
        out.append(round(lr - sh[d], 3))
    print(f"HoxB window chr11:{s0:,}-{e0:,}: me3 peak bins {int(m.sum())}, excess vs q01 by date {out}")
