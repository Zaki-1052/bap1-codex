# research/reviews/opus_audit/offset_consumers/code/dispositions.py
"""Bulk disposition of every screened candidate file (heuristic, by content), so that files not entered
individually in consumers.tsv still have a recorded reason.
Classes (first match wins):
  in_consumers_tsv            listed individually in consumers.tsv
  R_rnorm_function_only       only 'rnorm' hits are R's rnorm() random generator
  methylation_or_rna_bigwig   reads bigWigs, but only methylation/RNA/PC1/external names appear
  archival_tool               vendored or archival tool code (TOBIAS, LoopBin, ALLCools)
  normalization_producer      media_normalization / cut-run-repo normalization scripts (producers)
  output_or_config_table      a .tsv/.json/.yaml listing track paths (no statistic)
  reads_lab_tracks_unlisted   names lab CUT&RUN tracks or Astra track columns but not individually classified
  no_track_values             matched only on a shared reader import (fetch/measure) without track names
Results: ../results/dispositions.tsv and a count table in the log.
"""
import re, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parents[1]
S = HERE / "results/search"
cons = pd.read_csv(HERE / "consumers.tsv", sep="\t")
listed = set(cons.file)
files = set()
for f in (S / "repo_candidates.txt").read_text().split():
    files.add("/data2/codex/" + f)
for f in (S / "candidate_files.txt").read_text().split():
    if f.startswith("research/"):
        files.add("/data2/codex/" + f)
for name in ["astra_core_consumers.txt", "track_column_users.txt"]:
    for f in (S / name).read_text().split():
        files.add("/data2/codex/research/" + f.lstrip("./"))
LAB = re.compile(r"H2AK119ub(Ctrl|Mut|_ctrl|_mut)|H3K27ac(Ctrl|Mut|_ctrl|_mut)|H3K27me3(Ctrl|Mut|ctrl|mut|_ctrl|_mut)|ATAC(ctrl|mut)|MeCP2(Ctrl|Mut)|"
                 r"H3K4me3(Ctrl|Mut)|H3K27me1(Ctrl|Mut)|H3K36me3(Ctrl|Mut)|rnorm\.bw|_norm\.bw|genomewide_plots|HISTONE_BIGWIGS|MECP2_FILES\$(ctrl|mut)_bw|"
                 r"(adult|P12|P13|early)_(ub|ac|me3|atac|ring|gst|k36me2|k36me3|z|zac|zub|ctcf|k4|k27me1)_(ctrl|mut)|tracknames\(|tracks\(\)|get_signal\(|"
                 r"lab_(adult|P12)_|_(ub|ac|me3|ring|k36me2|z|zub|zac|gst|k4|atac)(12)?_d\b")
METH = re.compile(r"(mc|hmc|CG_|CHG|CHH|methylation|noncg|ecker|RNA|PC1|rnaseq|tet_ko|GSE|external)", re.I)
rows = []
for f in sorted(files):
    p = Path(f)
    if not p.exists():
        rows.append(dict(file=f, disposition="missing_now")); continue
    t = p.read_text(errors="replace")
    if f in listed:
        d = "in_consumers_tsv"
    elif any(k in f for k in ["/TOBIAS/", "/LoopBin/", "/ALLCools/"]):
        d = "archival_tool"
    elif "/media_normalization/" in f or "cut-run-repo" in f or "/media_ap_tests/" in f:
        d = "normalization_producer"
    elif p.suffix in (".tsv", ".json", ".yaml", ".yml", ".txt"):
        d = "output_or_config_table"
    elif LAB.search(t):
        d = "reads_lab_tracks_unlisted"
    elif re.search(r"\brnorm\(", t) and not re.search(r"pyBigWig|import\.bw|BigWigFile|computeMatrix", t):
        d = "R_rnorm_function_only"
    elif re.search(r"pyBigWig|import\.bw|BigWigFile|computeMatrix|bigwig", t, re.I) and METH.search(t):
        d = "methylation_or_rna_bigwig"
    else:
        d = "no_track_values"
    owner = "lab" if "/repos/" in f else ("Opus" if ("ub_composition" in f or "opus_" in f or "temporal_order" in f) else "Astra")
    rows.append(dict(file=f, owner=owner, disposition=d))
D = pd.DataFrame(rows)
D.to_csv(HERE / "results/dispositions.tsv", sep="\t", index=False)
print(len(D), "screened files")
print(D.groupby(["owner", "disposition"]).size().unstack(fill_value=0).to_string())
u = D[D.disposition.eq("reads_lab_tracks_unlisted")]
u = u.assign(folder=u.file.str.replace("/data2/codex/", "").str.split("/").str[:3].str.join("/"))
print("\nreads_lab_tracks_unlisted by folder:")
print(u.groupby("folder").size().sort_values(ascending=False).to_string())
