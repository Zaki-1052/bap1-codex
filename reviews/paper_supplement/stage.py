# reviews/paper_supplement/stage.py
"""Test the S1F stage and read numerical encodings from the archived SVG."""
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import tempfile
import xml.etree.ElementTree as ET

import matplotlib as mpl
import numpy as np
import pandas as pd
import sklearn


def check_svg(svg, table):
    ns = {"s":"http://www.w3.org/2000/svg"}
    g = ET.parse(svg).find(".//s:g[@id='axes_1']", ns)
    column_labels = [t.text for t in g.findall(".//s:g[@id='matplotlib.axis_1']//s:text", ns)]
    row_labels = [t.text for t in g.findall(".//s:g[@id='matplotlib.axis_2']//s:text", ns)]
    assert column_labels == list(table["query"].unique())
    assert row_labels == list(table.region.unique())
    radii = {e.get("id"):float(e.get("d").split()[2]) for e in g.findall(".//s:defs/s:path", ns)
             if e.get("d","").startswith("M 0 ")}
    dots = [u for e in g.findall("./s:g", ns) if e.get("id","").startswith("PathCollection_")
            for u in e.findall(".//s:use", ns)]
    xx = sorted(set(float(u.get("x")) for u in dots))
    yy = sorted(set(float(u.get("y")) for u in dots))
    assert (len(xx),len(yy),len(dots)) == (8,4,32)
    cmap = mpl.colormaps["RdBu_r"]
    norm = mpl.colors.Normalize(-3, 3)
    max_err = 0
    pink = []
    for e in g.findall("./s:g/s:path", ns):
        if e.get("style") == "fill: #f7d9d9":
            coords = np.asarray([float(v) for v in re.findall(r"[\d.]+",e.get("d"))]).reshape(-1,2)
            assert coords.shape == (4,2)
            pink.append(coords.mean(axis=0))
    assert len(pink) == (~table.sig).sum()
    seen = set()
    for u in dots:
        x,y = float(u.get("x")),float(u.get("y"))
        i,j = yy.index(y),xx.index(x)
        seen.add((i,j))
        row = table[(table.row_i==i) & (table.col_j==j)].squeeze()
        assert "fill: " + mpl.colors.to_hex(cmap(norm(row.log2OR))) in u.get("style")
        r = radii[u.get("{http://www.w3.org/1999/xlink}href")[1:]]
        max_err = max(max_err, abs(r - np.sqrt(40+9*row.pct_in_region)/2))
        assert (not row.sig) == any(np.allclose([x,y], xy, atol=1e-5, rtol=0) for xy in pink)
    assert max_err < 1.e-6 and len(seen) == 32
    print("Verified 32 SVG cells, axis labels, RGB fills, dot radii and",len(pink),
          "pink backgrounds. Largest radius error",max_err,"pt.")


paper = Path(sys.argv[1])
s1 = paper / "Supplementary/S1_data_quality_compartments"
stage = s1 / "stage_s1_data.py"
out = Path(sys.argv[2])
print(sys.version, mpl.__version__, sklearn.__version__)
entries = []
for f in [stage, paper/"Figure1_domain_remodeling/scripts/pc1_diff_loader.py",
          paper/"Figure1_domain_remodeling/scripts/artifact_mask.py",
          paper/"reference/homer/adult_compartments.txt",
          *(paper/"Figure1_domain_remodeling/results").glob("compartment_switch_differential_*_25kb.csv"),
          paper/"reference/masks/250123blacklist.bed", s1/"results/S1_pc1_diff_P13.csv"]:
    entries.append((f,hashlib.sha256(f.read_bytes()).hexdigest()))
pd.DataFrame(entries,columns=["path","sha256"]).to_csv(out/"stage_inputs.tsv",sep="\t",index=False)
source = stage.read_text()
assert source.count('RES = HERE / "results"') == 1 and source.count("# ---------------- F:") == 1
with tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"]) as tmp:
    # Keep every lab input read-only. Change only the output directory in memory.
    scratch = Path(tmp)
    adjusted = source.replace('RES = HERE / "results"', 'RES = Path(' + repr(str(scratch)) + ')')
    namespace = {"__file__":str(stage)}
    try:
        exec(compile(adjusted,str(stage),"exec"), namespace)
    except NameError as exc:
        print("Fresh stage stopped on line",exc.__traceback__.tb_next.tb_lineno,repr(exc))
        assert exc.name == "pcs" and exc.__traceback__.tb_next.tb_lineno == 49
    else:
        raise RuntimeError("Expected the saved staging script to stop in the PCA block")
    stem = "S1_overlap_cmpt_P13"
    assert not (scratch/(stem+".csv")).exists()
    code = source[source.index("# ---------------- F:"):]
    exec(compile(code,str(stage),"exec"), {"Path":Path,"pd":pd,"RES":scratch})
    expected = pd.read_csv(s1/"results"/(stem+".csv"))
    got = pd.read_csv(scratch/(stem+".csv"))
    pd.testing.assert_frame_equal(got,expected,atol=1e-14,rtol=1e-14)
    print("Isolated F block matches saved CSV, rows and columns",got.shape)
    check_svg(s1/"panels"/(stem+".svg"), got)
    saved = json.loads((s1/"S1_plot.ipynb").read_text())["cells"][9]
    assert 'RESULTS / "S1_overlap_cmpt_P13.csv"' in ''.join(saved['source'])
    print("S1_plot.ipynb cell 10, saved printout")
    for item in saved["outputs"]:
        text = "".join(item.get("text", [])).strip()
        if text:
            print(text)
