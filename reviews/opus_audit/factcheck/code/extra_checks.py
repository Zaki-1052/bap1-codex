# research/reviews/opus_audit/factcheck/code/extra_checks.py
"""Saved versions of the checks that were first run interactively, plus the coverage join of factcheck.tsv
against every value-bearing line of the frozen OPUS_REPORT.md. Prints labelled results; writes coverage.tsv.
Usage: python -B extra_checks.py <frozen_dir> <factcheck_tsv> <coverage_out_tsv>
"""
import glob, gzip, json, re, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.power import TTestIndPower

R = Path("/data2/codex/research")
U = R / "investigations/ub_composition"
frozen, fct, cov_out = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
rd = lambda p, **k: pd.read_csv(p, sep="\t", **k)

print("## 1. Offset for 2024-07-25 and 2025-05-14: log of mean totals vs mean of log totals (readable autosomes, lab tracks)")
p = rd(U / "results/p99_other_marks.tsv")
p = p[p["mark"] == "H2AK119ub"]
for d, g in p.groupby("date"):
    m, c = g[g.genotype == "mut"].readable_total, g[g.genotype == "ctrl"].readable_total
    print(d, f"n={len(c)}v{len(m)}", "log2(mean mut/mean ctrl) =", round(np.log2(m.mean() / c.mean()), 4),
          "| mean log2 mut - mean log2 ctrl =", round(np.log2(m).mean() - np.log2(c).mean(), 4))
print("verify_lab_scale.py uses log2(mean/mean) (line 53); reviews/opus_redteam/code/claim1_gate.py uses mean of log2 (lines 93-94).")

print("\n## 2. Power: 0% vs +12% at CV 10%")
for pw in (0.8, 0.9):
    print("power", pw, "n per group", round(TTestIndPower().solve_power(effect_size=0.12 / 0.10, alpha=0.05, power=pw), 2))
print("2^0.16 =", round(2 ** 0.16, 4), "| 2^-0.164 =", round(2 ** -0.164, 4))

print("\n## 3. Hox genes in the adult nuclear RNA model")
s = rd(R / "investigations/rna/tables/salmon_adult_adjusted_genes.tsv")
h = s[s.gene_symbol.str.match(r"^Hox[a-d]\d+$", na=False)]
print("protein-coding-style Hox symbols:", len(h), "| in model:", int(h.in_model.astype(str).eq("True").sum()))
print(h[h.in_model.astype(str) == "True"][["gene_symbol", "baseMean", "log2FoldChange", "padj"]].to_string(index=False))

print("\n## 4. deepTools matrix sample labels (H2AK119ub heatmaps)")
for d in sorted(glob.glob("/data/rs_256/genomewide_plots/*/")):
    if "h2ak119ub" not in d.lower():
        continue
    for f in sorted(glob.glob(d + "*.gz"))[:1]:
        with gzip.open(f, "rt") as fh:
            hdr = fh.readline()
        lab = json.loads(hdr.lstrip("@")).get("sample_labels", [])
        print(Path(d).name, len(lab), lab[0], "...", lab[-1])

print("\n## 5. Astra's records since her last commit")
print(subprocess.run(["git", "-C", str(R), "-c", "gc.auto=0", "diff", "--stat", "d125803", "9f8c747", "--", "STATUS.md", "CONTINUATION.md",
                      "FINDINGS.md", "memory/", "README.md", "literature/README.md"], capture_output=True, text=True).stdout)

print("## 6. Full-text [F] sources in literature/opus_novelty.md")
nov = (R / "literature/opus_novelty.md").read_text()
names = set()
for line in nov.splitlines():
    if "[F]" in line and not line.startswith("- [F] means"):
        m = re.findall(r"(Lov\w+|Egan|Reske|Parmar|Fursova|Kolovos|Conway|Campagne|Wang|Kang)", line)
        names.update(m[:1] if "Kolovos reports" not in line else m)
print(len(names), sorted(names))

print("\n## 7. Hox clusters against the +/-250 kb surround (K27me3 peak bins)")
hx = rd(U / "specific/results/hox_by_date.tsv")
hx = hx[hx.region == "me3_peak_bins"]
print(hx.groupby("cluster").excess_local250.agg(["mean", lambda x: int((x < 0).sum())]).round(3).rename(columns={"<lambda_0>": "n_negative_of_4"}).to_string())

print("\n## 8. P12 H3K27me3 by pair; 'bound' = ub_other + active + bivalent + me3_only (other_assays/code/summarize_other.py l.34)")
ue = rd(U / "other_assays/results/unit_effects.tsv", dtype={"unit": str})
ue = ue[(ue.assay == "H3K27me3_P12") & (ue.route == "pairs") & (ue.dedup == "unique") & (ue.unit_type == "pair")]
cols = ["quiet", "bound", "me3_only", "bivalent", "ub_other", "active", "flank", "ov_up", "ov_down"]
print(ue[["unit"] + cols].round(3).to_string(index=False))
print("pair means:", ue[cols].mean().round(3).to_dict())

print("\n## 9. Quiet intergenic >500 kb (quiet_only_no_diffbind), per date")
dd = rd(U / "sensitivity/results/distance_date_effects.tsv")
dd = dd[(dd.gene_set == "intergenic") & (dd.exclusion == "quiet_only_no_diffbind") & (dd.distance == ">500kb")]
print(dd[["date", "log2_mut_ctrl"]].round(4).to_string(index=False), "| mean", round(dd.log2_mut_ctrl.mean(), 4))
sm = rd(U / "sensitivity/results/distance_summary.tsv")
sm = sm[(sm.exclusion == "quiet_only_no_diffbind") & (sm.gene_set == "intergenic")].set_index("distance").mean_over_dates
print("all strata (sensitivity README table: +0.36 +0.19 +0.04 -0.10 -0.21 -0.27 -0.29):", sm.reindex(["5-10kb", "10-20kb", "20-50kb", "50-100kb", "100-200kb", "200-500kb", ">500kb"]).round(4).to_dict())

print("\n## 10. ESC H3K27me3 domains: share, rx (fly + input) and fly-only")
e = rd(U / "esc_control/results/pair_effects.tsv")
e = e[(e["mark"] == "tri") & (e["mode"] == "all") & (e["mask"] == "esc") & (e.group.isin(["me3_only", "quiet", "readable"]))]
print(e[["pair", "group", "log2_share", "log2_rx", "log2_fly"]].round(3).to_string(index=False))

print("\n## 11. Coverage: value-bearing lines of the frozen report vs factcheck.tsv locations")
strip = [r"H\d[A-Z0-9]*(?:K\d+)?(?:ub|ac|me\d|ac)?\w*", r"\bRING1B\b", r"\b(?:19|20)\d\d(?:-\d\d-\d\d)?\b", r"\bP\d+\b", r"\bchr\d+\b",
         r"Figures?\s+\S+", r"\bl\.\s?\d+", r"\b[OFS]\d\b", r"\b\d[A-Z]\b", r"5\.5|5\.2|4\.8", r"\bmm10\b", r"\d\d:\d\d", r"Ctrl\d|Mut\d",
         r"4632e8ff\S*", r"\[[^\]]*\]\([^)]*\)", r"`[^`]*`", r"Hox[a-d]?\d*", r"\bpair \d\b", r"^\s*\|?\s*\d\s*\|", r"^\s*\d+\.", r"\bv\d\b", r"\b\d+ v \d+\b", r"\(\d\)"]
val = re.compile(r"[−+\-]?\d+(?:[.,]\d+)?\s?%?|×\d")
fc = rd(fct)
covered = set()
for loc in fc.location.astype(str):
    for m in re.finditer(r"R l\.(\d+)(?:-(\d+))?", loc):
        a = int(m.group(1)); b = int(m.group(2) or a)
        covered.update(range(a, b + 1))
    for m in re.finditer(r"(?:,|;)\s*l\.(\d+)(?:-(\d+))?", loc):
        if loc.strip().startswith("R"):
            a = int(m.group(1)); b = int(m.group(2) or a)
            covered.update(range(a, b + 1))
rows = []
for i, line in enumerate((frozen / "OPUS_REPORT.md").read_text().splitlines(), 1):
    t = line
    for pat in strip:
        t = re.sub(pat, " ", t)
    vals = [v for v in val.findall(t) if re.search(r"[.,%×]|\d\d", v)]
    if vals:
        rows.append({"line": i, "values": " ".join(vals), "covered": i in covered, "text": line.strip()[:140]})
cv = pd.DataFrame(rows)
cv.to_csv(cov_out, sep="\t", index=False)
print("value-bearing report lines:", len(cv), "| with a factcheck row:", int(cv.covered.sum()), "| without:", int((~cv.covered).sum()))
print(cv[~cv.covered][["line", "values", "text"]].to_string(index=False))
