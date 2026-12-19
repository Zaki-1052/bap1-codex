# research/reviews/opus_audit/rederive_me3_compartment/territory_check.py
"""Territory shares of the blind labels for both ub peak sets, and cross-tab against Opus's npz."""
import numpy as np, pandas as pd, time
L = np.load("/data2/codex/work/scratch/opus_audit/rederive_me3_compartment/labels.npz")
O = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
names = ["unreadable","me3_only","bivalent","active","ub_other","flank","quiet_genic","quiet_inter"]
CH = [f"chr{i}" for i in range(1,20)]
print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
for tag in ("std","v3"):
    cnt = np.zeros(8)
    for c in CH:
        cnt += np.bincount(L[f"cls_{tag}_{c}"], minlength=8)
    r = cnt[1:]/cnt[1:].sum()
    print(tag, "readable bins", int(cnt[1:].sum()), " ".join(f"{n}={100*v:.2f}%" for n,v in zip(names[1:], r)))
# cross-tab with Opus labels (codes unknown, so cross-tab)
for tag in ("std","v3"):
    ct = np.zeros((8, 256), np.int64)
    for c in CH:
        a = L[f"cls_{tag}_{c}"].astype(np.int64); b = O[f"lab_{c}"].astype(np.int64)
        ct += np.bincount(a*256+b, minlength=8*256).reshape(8,256)
    cols = np.where(ct.sum(0)>0)[0]
    df = pd.DataFrame(ct[:, cols], index=names, columns=[f"opus{c}" for c in cols])
    print(tag); print(df.to_string())
    best = df.max(1).sum()/df.values.sum()
    print(tag, "fraction of bins on the diagonal-equivalent (row max)", round(best,6))
# overlay cross-tab
ct = np.zeros((4,256),np.int64)
for c in CH:
    ct += np.bincount(L[f"ovl_{c}"].astype(np.int64)*256+O[f"ovl_{c}"].astype(np.int64), minlength=4*256).reshape(4,256)
cols=np.where(ct.sum(0)>0)[0]
print(pd.DataFrame(ct[:,cols], index=["none","up","down","inv"], columns=[f"opus{c}" for c in cols]).to_string())
# readable fraction agreement
d=0; n=0
for c in CH:
    d += np.abs(L[f"rf_{c}"]-O[f"rf_{c}"]).max(); n+=1
print("max |rf difference| summed over chromosome maxima", d)
