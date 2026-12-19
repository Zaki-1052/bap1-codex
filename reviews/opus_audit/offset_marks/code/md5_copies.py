# research/reviews/opus_audit/offset_marks/code/md5_copies.py
"""Byte-identical copies of the audited tracks.

Input: an inventory of *.bw files (size<TAB>path) made with
  find /data/rs_256 /data2/rs_256 /media/rs_256 /data2/codex/repos -name '*.bw' -type f -printf '%s\t%p\n'
For every audited track (plotted and base, sets.tsv) all inventory files of exactly the same size are
md5-hashed together with it. Output rows: track, role (plotted/base), path, copy_path, same_md5.
"""
import hashlib, sys, time
import pandas as pd

inv = pd.read_csv(sys.argv[1], sep="\t", header=None, names=["size", "path"])
S = pd.read_csv(sys.argv[2], sep="\t", dtype=str).fillna("")
out = sys.argv[3]
cache = {}


def md5(p):
    if p not in cache:
        h = hashlib.md5()
        with open(p, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 22), b""):
                h.update(chunk)
        cache[p] = h.hexdigest()
    return cache[p]


rows = []
for _, r in S.iterrows():
    for role, p in (("plotted", r.path), ("base", r.base_path)):
        if not p:
            continue
        sz = inv.loc[inv.path == p, "size"]
        if sz.empty:
            raise SystemExit(f"{p} not in inventory")
        same = inv[(inv["size"] == int(sz.iloc[0])) & (inv.path != p)]
        for q in same.path:
            rows.append(dict(set_id=r.set_id, track=r.track, role=role, path=p, md5=md5(p), copy_path=q,
                             copy_md5=md5(q), identical=md5(p) == md5(q)))
        print(time.strftime("%H:%M:%S"), r.track, role, len(same), flush=True)
pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
print("files hashed:", len(cache))
