# research/reviews/opus_audit/factcheck/code/check_links.py
"""Check that every relative Markdown link and image in the audited documents resolves, including #anchors
(GitHub-style slugs of headings), and that paths named in REPRODUCE.md code comments and commands exist.
Usage: python -B check_links.py <out_tsv>
"""
import re, sys, glob
from pathlib import Path

ROOT = Path("/data2/codex/research")
DOCS = ["OPUS_REPORT.md", "OPUS_HANDOFF.md", "README.md", "investigations/ub_composition/README.md",
        "investigations/ub_composition/REPRODUCE.md", "reviews/opus_fable/README.md"]
link = re.compile(r"!?\[[^\]]*\]\(([^)\s]+)\)")


def slug(h):
    h = h.strip().lower()
    h = re.sub(r"[^\w\- ]", "", h)
    return h.replace(" ", "-")


def anchors(md):
    return {slug(m.group(1)) for m in re.finditer(r"^#+\s+(.*)$", md.read_text(), re.M)}


rows = []
for d in DOCS:
    p = ROOT / d
    for i, line in enumerate(p.read_text().splitlines(), 1):
        for m in link.finditer(line):
            tgt = m.group(1)
            if re.match(r"^(https?:|mailto:)", tgt):
                rows.append((d, i, tgt, "external_not_checked"))
                continue
            path, _, anc = tgt.partition("#")
            f = (p.parent / path).resolve() if path else p
            ok = f.exists()
            status = "ok" if ok else "MISSING"
            if ok and anc:
                status = "ok" if (f.is_file() and anc in anchors(f)) else "ANCHOR_MISSING"
            rows.append((d, i, tgt, status))
# paths named in the ub_composition REPRODUCE.md text (not Markdown links)
rep = ROOT / "investigations/ub_composition/REPRODUCE.md"
named = ["../../code/opus/bam_fragments.py", "../fragments/README.md", "../../manifests/inputs.tsv"]
abs_named = ["/data2/codex/work/retained/fragments", "/data2/codex/work/retained/opus/fragments_me3_adult",
             "/data2/codex/work/retained/contacts/pc1_bins.parquet", "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi",
             "/data2/codex/repos/early-modality/data/PI/adult", "/data/rs_256/genomewide_plots", "/data2/codex/work/environments/astra",
             "/data2/codex/work/environments/mariner_env", "/data2/codex/work/cache/mpl"]
for n in named:
    rows.append(("investigations/ub_composition/REPRODUCE.md", 0, n, "ok" if (rep.parent / n).resolve().exists() else "MISSING"))
for n in abs_named:
    rows.append(("investigations/ub_composition/REPRODUCE.md", 0, n, "ok" if Path(n).exists() else "MISSING"))
jobs = glob.glob("/data2/codex/work/retained/opus/fragments/jobs*.txt")
rows.append(("investigations/ub_composition/REPRODUCE.md", 0, "work/retained/opus/fragments/jobs*.txt", f"ok ({len(jobs)} files)" if jobs else "MISSING"))
# scripts named in REPRODUCE command lines
for m in re.finditer(r"code/([\w]+\.py)", rep.read_text()):
    for base in [rep.parent, ROOT / "investigations/temporal_order"]:
        if (base / "code" / m.group(1)).exists():
            break
    else:
        rows.append(("investigations/ub_composition/REPRODUCE.md", 0, "code/" + m.group(1), "MISSING"))
with open(sys.argv[1], "w") as fh:
    fh.write("doc\tline\ttarget\tstatus\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
bad = [r for r in rows if not str(r[3]).startswith(("ok", "external"))]
print(len(rows), "links/paths checked;", sum(1 for r in rows if r[3] == "external_not_checked"), "external;", len(bad), "problems")
for r in bad:
    print("PROBLEM", r)
