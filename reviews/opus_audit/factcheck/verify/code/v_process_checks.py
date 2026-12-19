# research/reviews/opus_audit/factcheck/verify/code/v_process_checks.py
"""Saved versions of the provenance/process checks for FC5, FC6, FC7, FC9 (read-only; prints evidence lines and counts)."""
import re, subprocess, hashlib
from pathlib import Path
import numpy as np, pandas as pd
R = Path("/data2/codex/research"); U = R / "investigations/ub_composition"
def md5(p): return hashlib.md5(Path(p).read_bytes()).hexdigest()
print("## md5 of audited documents now")
for p in ["OPUS_REPORT.md", "investigations/ub_composition/README.md", "investigations/ub_composition/REPRODUCE.md",
          "OPUS_HANDOFF.md", "memory/hypotheses.md"]:
    print(p, md5(R / p))
rep = (R / "OPUS_REPORT.md").read_text().splitlines()
print("\n## FC5 Fable count")
fab = (R / "reviews/opus_fable/README.md").read_text().splitlines()
rows = [l for l in fab if re.match(r"^\| \d+ \|", l)]
print("advice-log table rows:", len(rows), "| numbers:", [l.split("|")[1].strip() for l in rows])
print("row 8:", rows[-1][:260])
print("report l.198:", rep[197][:200])
print("handoff:", [l[:200] for l in (R / "OPUS_HANDOFF.md").read_text().splitlines() if "consultation" in l.lower()][:2])
reg = (R / "memory/hypotheses.md").read_text().splitlines()
for key in ["Correction to the H3K27me3 reading (13:51 UTC; Fable)", "Revision of O5 and of the signal-versus-background crux"]:
    l = [x for x in reg if key in x]
    print("register:", l[0][:330] if l else "NOT FOUND")
print([x.strip()[:200] for x in reg if "Superseded wording" in x])
print("\n## FC6 process statements")
nov = (R / "literature/opus_novelty.md").read_text()
F = sorted({m.group(1) for m in re.finditer(r"\*\*([A-Z][\w\u00e9\u00f6]+)[^*\n]*?\[F\]", nov)} |
           {m.group(1) for m in re.finditer(r"- ([A-Z][\w\u00e9\u00f6]+) [^\n]*?\[F\]", nov)})
print("[F]-tagged entries in novelty note (raw tag count):", nov.count("[F]") - 1, "| distinct first-author tokens:", F)
lit = Path("/data2/codex/work/scratch/claude-1000/-data2-codex/4632e8ff-15b6-45b6-9a22-f3e59eb1bde7/scratchpad/lit")
xs = sorted(p.name for p in lit.glob("*.xml"))
print("full-text XML copies in literature scratch:", len(xs), xs)
print("report l.149:", rep[148][:230])
print(subprocess.run(["git", "-C", str(R), "-c", "gc.auto=0", "diff", "--stat", "d125803", "9f8c747", "--",
                      "STATUS.md", "CONTINUATION.md", "FINDINGS.md", "README.md", "memory/", "literature/README.md"],
                     capture_output=True, text=True).stdout)
agent = [d.name for d in sorted(U.iterdir()) if d.is_dir() and (d / "README.md").exists() and
         "Delegated" in (d / "README.md").read_text()[:600] or (d.is_dir() and d.name == "verify")]
rev = [d.name for d in sorted((R / "reviews").glob("opus_*")) if d.is_dir() and d.name not in ("opus_fable", "opus_audit")]
print("delegated folders in ub_composition:", agent, "| reviews:", rev, "| total", len(agent) + len(rev))
print("compartment/ has README:", (U / "compartment/README.md").exists())
pc = (R / "investigations/polycomb/README.md").read_text()
print("polycomb:", [s.strip()[:220] for s in pc.split("\n") if "1,685" in s][:1])
print("\n## FC7 IgG sweep bound")
T = pd.read_csv(U / "results/igg_class_shares.tsv", sep="\t", index_col=0).drop("quiet")
bc, bm = (T.ub_ctrl / T.IgG_ctrl), (T.ub_mut / T.IgG_ctrl)
print("control bound", round(bc.min(), 4), bc.idxmin(), "| mutant bound", round(bm.min(), 4), bm.idxmin())
Tq = pd.read_csv(U / "results/igg_class_shares.tsv", sep="\t", index_col=0)
for b in [0.5, 0.55, 0.6, 0.605, 0.607, float(bm.min()) - 1e-9]:
    sc = (Tq.ub_ctrl - b * Tq.IgG_ctrl) / (1 - b); sm = (Tq.ub_mut - b * Tq.IgG_ctrl) / (1 - b)
    sc.loc["quiet"] = sc[["quiet_inter", "quiet_genic"]].sum(); sm.loc["quiet"] = sm[["quiet_inter", "quiet_genic"]].sum()
    d = np.log2(sm / sc)
    print(f"b={b:.5f}: domains-minus-quiet {d['me3_only'] - d['quiet']:+.3f} (mut quiet_inter signal {sm['quiet_inter']:.5f}, mut quiet_genic {sm['quiet_genic']:.4f})")
print("report l.60:", rep[59][:220])
print("\n## FC9 README / REPRODUCE / manifests")
rd = (U / "README.md").read_text().splitlines()
for i in [4, 80, 86, 100, 111]:
    print(f"README l.{i}:", rd[i - 1][:260])
print("REPRODUCE l.2:", (U / "REPRODUCE.md").read_text().splitlines()[1])
hit = [p.name for p in (R / "manifests").glob("*.tsv") if re.search(r"IgG_aligned|pearson_corr", p.read_text())]
print("manifests mentioning the 2023 IgG tracks:", hit)
print("fable row 5 response mentions:", "Slack correction sent at 12:51" in rows[4])
