# research/reviews/opus_audit/rederive_me3_compartment/verify/label_concordance.py
"""Compare the verifier's labels with Opus's labels_50bp.npz (class mapped to 5 codes; overlay)."""
import sys
import numpy as np
from datetime import datetime, timezone
CH = [f"chr{i}" for i in range(1, 20)]
mine = np.load(sys.argv[1]); op = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
mp = np.array([0, 0, 3, 3, 2, 3, 1, 4], np.uint8)
n = agree = oagree = 0; terr = np.zeros(5, np.int64); terr_op = np.zeros(5, np.int64)
for c in CH:
    a = mine[f"cls__{c}"]; b = mp[op[f"lab_{c}"]]
    assert a.size == b.size, c
    n += a.size; agree += int((a == b).sum()); oagree += int((mine[f"ovl__{c}"] == op[f"ovl_{c}"]).sum())
    terr += np.bincount(a, minlength=5); terr_op += np.bincount(b, minlength=5)
print(datetime.now(timezone.utc).isoformat())
print("bins", n, "class agreement", agree / n, "disagreeing", n - agree, "overlay agreement", oagree / n)
print("territory share of readable (quiet, me3_only, active, other):", (terr[:4] / terr[:4].sum()).round(5), "opus", (terr_op[:4] / terr_op[:4].sum()).round(5))
