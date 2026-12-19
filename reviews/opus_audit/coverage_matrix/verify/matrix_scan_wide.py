# research/reviews/opus_audit/coverage_matrix/verify/matrix_scan_wide.py
"""Wider check of CM6: is any deepTools matrix built from the truncated H2AK119ubCtrl5-ab.bw?

The auditor globbed only matrix_*.gz. Here every *.gz (any name, any depth) in both genomewide_plots
trees is opened; a file counts as a deepTools matrix if its first line starts with '@{'.
Also re-tests the size and readability of the Ctrl5 track copies. Read only.
Run: /data2/codex/work/environments/astra/bin/python -I matrix_scan_wide.py > logs/matrix_scan_wide.log 2>&1
"""
import datetime as dt
import gzip
import json
import os
import sys

import pyBigWig

ROOTS = ["/data/rs_256/genomewide_plots", "/data2/rs_256/genomewide_plots"]


def stamp(msg):
    print(f"[{dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')} UTC] {msg}", flush=True)


def main():
    stamp("start")
    n_gz = n_mat = n_ab = n_ctrl5 = 0
    for root in ROOTS:
        for dp, _, fs in os.walk(root):
            for f in fs:
                if not f.endswith(".gz"):
                    continue
                p = os.path.join(dp, f)
                n_gz += 1
                try:
                    with gzip.open(p, "rt") as fh:
                        first = fh.readline()
                except Exception as e:
                    print(f"GZ_UNREADABLE\t{p}\t{type(e).__name__}")
                    continue
                if not first.startswith("@{"):
                    continue
                n_mat += 1
                labels = json.loads(first[1:]).get("sample_labels", [])
                c5 = [l for l in labels if "ctrl5" in l.lower().replace("-", "").replace("_", "")]
                ab = [l for l in labels if l.endswith("-ab") or l.endswith("ab")]
                if ab:
                    n_ab += 1
                if c5:
                    n_ctrl5 += 1
                    print(f"CTRL5_LABEL\t{p}\t{','.join(c5)}\tname_is_matrix_star={f.startswith('matrix_')}")
    print(f"SCAN\tgz_files={n_gz}\tdeeptools_matrices={n_mat}\twith_ab_labels={n_ab}\twith_any_ctrl5_label={n_ctrl5}")
    g = "/data/rs_256/genomewide_plots"
    for name in ["H2AK119ubCtrl5.bw", "H2AK119ubCtrl5-ab.bw", "H2AK119ubCtrl5ab.bw"]:
        p = f"{g}/{name}"
        size = os.path.getsize(p) if os.path.exists(p) else None
        try:
            bw = pyBigWig.open(p)
            ok = bw is not None and bw.chroms() is not None
            if bw is not None:
                bw.close()
        except RuntimeError:
            ok = False
        print(f"TRACK\t{name}\tsize={size}\treadable={ok}")
    stamp("done")


if __name__ == "__main__":
    sys.exit(main())
