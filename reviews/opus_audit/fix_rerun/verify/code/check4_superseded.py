# research/reviews/opus_audit/fix_rerun/verify/code/check4_superseded.py
"""Check 4: every file the rerun overwrote has a superseded copy equal to its pre-rerun version.

Ground truth = git. Commit f3e434e (the rerun) vs its parent (e776d0d). For each path under code/opus and
investigations/ with status M, look for <dir>/superseded/<name>.halfpair and compare its git blob hash
(git hash-object) with the blob of <path> in the parent commit. Code files (*.py) have only git history as
their old copy; they are reported as such. Also lists every superseded/*.halfpair added in the commit and
whether its live counterpart changed (byte-identical copies of unchanged outputs are fine).
Usage: python check4_superseded.py OUT.tsv
"""
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO = Path("/data2/codex/research")
C, P = "f3e434e", "f3e434e^"


def git(*a):
    return subprocess.run(["git", "-C", str(REPO), *a], check=True, capture_output=True, text=True).stdout


rows = []
for line in git("diff", "--name-status", P, C, "--", "code/opus", "investigations/").splitlines():
    st, path = line.split("\t")
    p = Path(path)
    if st != "M":
        continue
    rec = {"path": path, "status": st}
    rec["parent_blob"] = git("rev-parse", f"{P}:{path}").strip()
    rec["commit_blob"] = git("rev-parse", f"{C}:{path}").strip()
    rec["live_blob"] = git("hash-object", str(REPO / path)).strip()
    sup = REPO / p.parent / "superseded" / (p.name + ".halfpair")
    rec["superseded_path"] = str(sup.relative_to(REPO))
    rec["superseded_exists"] = sup.exists()
    if sup.exists():
        rec["superseded_blob"] = git("hash-object", str(sup)).strip()
        rec["superseded_equals_parent"] = rec["superseded_blob"] == rec["parent_blob"]
        rec["superseded_in_commit"] = bool(git("ls-tree", C, "--", str(sup.relative_to(REPO))).strip())
    else:
        rec["superseded_blob"] = ""
        rec["superseded_equals_parent"] = False
        rec["superseded_in_commit"] = False
    rec["is_code"] = p.suffix == ".py"
    rec["old_copy"] = ("superseded .halfpair" if rec["superseded_equals_parent"] else
                       ("git history only (" + P + ")" if rec["is_code"] else "MISSING"))
    rec["live_equals_commit"] = rec["live_blob"] == rec["commit_blob"]
    rows.append(rec)
D = pd.DataFrame(rows)
# superseded copies of files that did not change in the commit
extra = []
for line in git("diff", "--name-status", P, C, "--", "investigations/").splitlines():
    st, path = line.split("\t")
    if st == "A" and path.endswith(".halfpair") and "/superseded/" in path:
        live = path.replace("/superseded/", "/").removesuffix(".halfpair")
        try:
            pb = git("rev-parse", f"{P}:{live}").strip()
        except subprocess.CalledProcessError:
            pb = ""
        cb = git("rev-parse", f"{C}:{live}").strip() if pb else ""
        sb = git("rev-parse", f"{C}:{path}").strip()
        extra.append({"superseded": path, "live": live, "live_changed_in_commit": pb != cb,
                      "superseded_equals_parent_live": sb == pb})
E = pd.DataFrame(extra)
D.to_csv(sys.argv[1], sep="\t", index=False)
E.to_csv(sys.argv[1].replace(".tsv", "_added.tsv"), sep="\t", index=False)
print(D[["path", "old_copy", "live_equals_commit"]].to_string(index=False))
print("\nM paths:", len(D), "with superseded==parent:", int(D.superseded_equals_parent.sum()),
      "code (git only):", int((~D.superseded_equals_parent & D.is_code).sum()),
      "MISSING:", int((D.old_copy == "MISSING").sum()))
print("\nadded .halfpair:", len(E), "equal to parent live:", int(E.superseded_equals_parent_live.sum()))
print(E[~E.superseded_equals_parent_live].to_string(index=False))
print(E[~E.live_changed_in_commit][["live"]].to_string(index=False))
