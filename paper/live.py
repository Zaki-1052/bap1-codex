# paper/live.py
"""Read-only checks of post-rename inputs and a fresh replay on disposable copies of panel staging code."""
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
import pandas as pd

from record import F1, F2, S1, HERE, ROOT, digest
LAB = Path("/data2/rs_256")
PAPER = LAB/"hic/cool/paper"
OUT = HERE/"evidence"
REF = ROOT/"reviews/audit_contacts"
PINS = {
    F1+"/scripts/build_panelC_table.py": "b6187a381775c3256791343886ba52ec11e4ad9ef1e4b74699870f2f26de434f",
    F2+"/scripts/stage_fig2_data.py": "4291ba02445cb71c2783c95eef71fd2e6376e8497421b2018641c6ca0590e75e",
    S1+"/stage_s1_data.py": "29a44de0b16fcc3ac4593e8ddfcc7c3af768d316868fa6ae8c84640fa582d30c",
    F1+"/scripts/pc1_diff_loader.py": "85cb538babfd73cafd22a97d691633e737087731bf06a6eb790fe053ce82cb13",
    F1+"/scripts/artifact_mask.py": "0c26beea6de85363cf5c298ee41f5f52f153201356b8167912d778a1a7a767dc"
}


def check_source():
    # The early snapshots are independent files. A recent re-staging changed paths and floating point text.
    orig = pd.read_table(HERE/"sources/manifest.tsv").fillna("")
    extra = pd.read_table(REF/"loops/inputs.tsv")
    extra = extra[extra.path.str.contains("/diffhic_3x3_loops_")]
    rows = [(a.source_relative_to_lab_root,a.sha256,a.copy) for a in orig.itertuples(index=False)]
    rows += [(str(Path(a.path).relative_to(LAB)), a.sha256, "") for a in extra.itertuples(index=False)]
    record = []
    for key, old, archived in rows:
        now = key.replace("diffhic/diffhic_troubleshoot","edger_differential/loops_edger").replace(
            "diffhic_3x3_loops_","edger_3x3_loops_")
        path = LAB/now
        if archived:
            assert digest((HERE/"sources"/archived).read_bytes()) == old
        current = digest(path.read_bytes())
        if current != old:
            print("Content revision", key, old[:12], "to", current[:12])
            # Existing evidentiary snapshots remain unchanged.
            assert key.endswith(("METHODS_hic_analysis.docx","README.md","Figure2_plot.ipynb",
                                 "stage_fig2_data.py","stage_s1_data.py")), key
        record.append(dict(earlier_path=key, live_path=now, original=old, current=current,
                           same_bytes=old==current, changed_path=now!=key))
    checks = pd.DataFrame(record)
    checks.to_csv(OUT/"live_sources.tsv",sep="\t",index=False)
    print("Rechecked", len(checks), "files.", checks.same_bytes.sum(),"identical digests,",
          checks.changed_path.sum(), "new paths.")
    c = json.loads((PAPER/F2/"Figure2_plot.ipynb").read_text())["cells"]
    current = "\n\n".join(f"cell {i} (0-based)\n"+''.join(c[i]["source"]) for i in [8,9])
    assert current == (HERE/"sources/2E_plot.txt").read_text()
    with ZipFile(PAPER/"METHODS_hic_analysis.docx") as z:
        ns = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
        tree = ET.fromstring(z.read("word/document.xml"))
    def extract(node):
        return "".join(el.text or "" for el in node.iter(ns+"t"))
    paragraphs = [extract(el) for el in tree.findall(f"{ns}body/{ns}p")]
    old = (HERE/"sources/methods_excerpt.txt").read_text().removesuffix("\n").split("\n\n")
    assert paragraphs[43]=="Enrichment testing" and "45. "+paragraphs[44] in old
    for row in tree.find(f"{ns}body/{ns}tbl").iter(ns+"tr"):
        assert " | ".join(extract(el) for el in row.iter(ns+"tc")) in old
    print("Enrichment paragraph and every Methods table row verified, Fig 2E source cells unchanged.")
    name = "F4G_k27me3_pc1_by_cko_direction.csv"
    got = pd.read_csv(PAPER/"Figure4_development/results"/name)
    prior = pd.read_csv(REF/"live"/name)
    join = ["chrom","start","end","timepoint"]
    a,b = [x.set_index(join,verify_integrity=True).sort_index() for x in (got,prior)]
    assert len(a)==10233 and a.index.equals(b.index)
    assert a.direction.equals(b.direction) and a.n_peaks.equals(b.n_peaks)
    assert (a.direction.eq("up") == a.Fold.gt(0)).all()
    err = (a[["Fold","FDR","PC1_ctrl"]]-b[["Fold","FDR","PC1_ctrl"]]).abs().max()
    assert err.max() < 1e-12
    print("All 10,233 labels agree in 4G. Numerical maximum absolute differences", err.to_dict())


def staging():
    with TemporaryDirectory(dir=Path(os.environ["WORK"])/"scratch") as scratch:
        wd = Path(scratch)
        for f, h in PINS.items():
            (wd/f).parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(PAPER/f,wd/f)
            assert digest((wd/f).read_bytes()) == h, f
        for f in [F1,F2]:
            (wd/f/"results").mkdir(exist_ok=True)
        for age in ["adult","P13"]:
            rel = f"{F1}/results/compartment_switch_differential_{age}_25kb.csv"
            shutil.copyfile(PAPER/rel,wd/rel)
        for rel in list(PINS)[:3]:
            f = wd/rel
            subprocess.run([sys.executable, "-I","-B", str(f)], cwd=f.parent, check=True)
        checks = []
        for folder in [F1, F2, S1]:
            for f in sorted((wd/folder/"results").glob("*.csv")):
                if f.name.startswith("compartment_switch_"):
                    continue
                original = PAPER/f.relative_to(wd)
                a, b = pd.read_csv(f), pd.read_csv(original)
                pd.testing.assert_frame_equal(a,b,atol=1e-12,rtol=1e-12)
                same = f.read_bytes() == original.read_bytes()
                if "overlap" in f.name:
                    assert same
                checks.append(dict(name=f.name, n=len(a), byte_identical=same, sha256=digest(original.read_bytes())))
        data = pd.DataFrame(checks)
        print(data.to_string(index=False))
        assert len(data)==11 and data.loc[data.name.str.contains("overlap"),"n"].sum()==142
        data.to_csv(OUT/"restaged.tsv",sep="\t",index=False)
        for f, h in PINS.items():
            assert digest((PAPER / f).read_bytes()) == h
    print("PASS all three overlap tables with original unmodified staging code, copies removed.")


if __name__ == "__main__":
    check_source()
    staging()
