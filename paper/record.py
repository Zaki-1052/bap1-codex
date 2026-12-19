# paper/record.py
"""Capture the plotted tables and the precise inputs to the short, read-only diagnostics."""
from pathlib import Path
from argparse import ArgumentParser
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from datetime import datetime, timezone
import hashlib
import csv
import json

HERE = Path(__file__).resolve().parent
F1, F2, S1 = "Figure1_domain_remodeling", "Figure2_active_cis_loops", "Supplementary/S1_data_quality_compartments"
ID1, ID2 = "261206_TAD_chr1chr2_fix", "261101_HM_in_loops"
ROOT = HERE.parent


def digest(data):
    return hashlib.sha256(data).hexdigest()


def collect(lab, save):
    save.mkdir(exist_ok=True, parents=True)
    paper = lab / "hic/cool/paper"
    overlap = lab / "workdir/overlap"
    records = []
    def capture(path, name, copy=True):
        st = path.stat()
        data = path.read_bytes()
        assert path.stat().st_mtime_ns == st.st_mtime_ns and len(data) == st.st_size
        if copy:
            f = save / name
            if f.exists() and f.read_bytes() != data:
                raise ValueError(f"Source revision changed for {path}. Compare in a different output folder.")
            f.write_bytes(data)
            assert digest(f.read_bytes()) == digest(data)
        records.append([str(path.relative_to(lab)), name if copy else "", len(data), digest(data),
                        datetime.fromtimestamp(st.st_mtime, timezone.utc).isoformat()])
        return data
    for folder, panel, plot, short, stem in [(F1, "1C", "Figure1_plot.ipynb", "figures", "F1C_overlap_enrichment"),
                                            (F2, "2E", "Figure2_plot.ipynb", "figures", "F2E_overlap_enrichment"),
                                            (S1, "S1F", "S1_plot.ipynb", "panels", "S1_overlap_cmpt_P13")]:
        p = paper / folder
        capture(p / ("results/"+stem+".csv"), stem+".csv")
        capture(p / short / (stem+".svg"), stem+".svg")
        capture(p / "README.md", panel+"_README.txt")
        src = json.loads(capture(p/plot, "", False))
        cells = [f"cell {i} (0-based)\n"+''.join(c["source"]) for i, c in enumerate(src["cells"])
                 if stem in ''.join(c["source"]) or "reference render" in ''.join(c["source"]).lower()]
        assert cells
        (save/(panel+"_plot.txt")).write_text("\n\n".join(cells))
    for path in [paper/F1/"scripts/build_panelC_table.py", paper/F2/"scripts/stage_fig2_data.py",
                 paper/S1/"stage_s1_data.py", overlap/"label_shuffle.R", overlap/"regioneReloaded.R",
                 overlap/"runs"/ID1/"run_261206.R", overlap/"runs"/ID2/"run_261101_HM_in_loops.R",
                 overlap/"runs/261026_loops_diffhic3x3/SUPP_permutation_methods.md",
                 overlap/"runs/261026_loops_diffhic3x3/run_261026.R", overlap/"runs/261101_inputs_capped/prep_capped_inputs.py"]:
        capture(path, path.name+".txt")
    for path in [paper/"reference/masks/mm10_permutation_mask.bed",
                 overlap/"runs"/ID2/"validation_permtest/permTest_validation.csv",
                 paper/F1/"results/panelC_overlap/HM_in_TAD_cmpt_fullpeak_combined_results.csv",
                 paper/F2/"results/panelE_overlap/HM_in_loops_fullpeak_combined.csv",
                 paper/F2/"results/panelE_overlap/loop_in_cmpt_combined_results.csv",
                 paper/F2/"results/panelE_overlap/DEG_in_loops_combined_results.csv"]:
        capture(path, path.name)
    for name in ["K27ac_consensus","K27me3_consensus","K119ub_consensus","ATAC_consensus","K27ac_up","K119ub_up",
                 "ATAC_up","loops_up","loops_down","loops_invariant"]:
        data = capture(overlap/"runs"/ID2/"beds"/(name+".bed"), name+".bed")
        if not name.startswith("loops_"):
            other = capture(overlap/"runs"/ID1/"beds"/(name+".bed"),"",False)
            assert data == other
    for name in ["loops_all"]:
        capture(overlap/"runs/261026_loops_diffhic3x3/beds"/(name+".bed"), name+".bed")
    file = paper/"METHODS_hic_analysis.docx"
    capture(file, "", False)
    ns = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    with ZipFile(file) as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    def extract(node):
        return "".join(el.text or "" for el in node.iter(ns+"t"))
    paras = [extract(el) for el in doc.findall(f"{ns}body/{ns}p")]
    tables = doc.findall(f"{ns}body/{ns}tbl")
    assert len(tables) == 1 and paras[43] == "Enrichment testing"
    selected = [f"{i+1}. {t}" for i, t in enumerate(paras) if i in (43,44,72,73) or "39,344" in t]
    for row in tables[0].iter(ns+"tr"):
        selected.append(" | ".join(extract(el) for el in row.iter(ns+"tc")))
    (save/"methods_excerpt.txt").write_text("\n\n".join(selected)+"\n")
    evidence = ["Figure4_development/results/F4G_k27me3_pc1_by_cko_direction.csv",
                "Figure2_active_cis_loops/results/F2C_anchor_type_composition.csv",
                "Figure2_active_cis_loops/results/F2F_loop_fate_by_class.csv",
                "reference/loops/diffhic_3x3_loops_adult_annotated.tsv",
                "reference/loops/diffhic_3x3_loops_P13_annotated.tsv"]
    for p in evidence:
        capture(paper / p, "", False)
    with (save/"manifest.tsv").open("w", newline="") as stream:
        w = csv.writer(stream, delimiter="\t", lineterminator="\n")
        w.writerow(["source_relative_to_lab_root", "copy", "bytes", "sha256", "mtime_utc"])
        w.writerows(records)
    for name, expected in [("1C", "a88a23f9b31dc9e60b42853369d6b868326d40d198fb44bc2b20dc8a8c106678"),
                           ("2E", "8dd905f8f2ec8bbeae65f594205e7b9f0f15e7b4c397e661cdbf82c5ab40b48e")]:
        assert digest((save/f"F{name}_overlap_enrichment.csv").read_bytes()) == expected
    print(len(records), "inputs recorded,", sum(bool(r[1]) for r in records), "exact copies")
    print("Both adult versions agree by SHA256 with the first reviewer.")


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--lab", type=Path, default=Path("/data2/rs_256"))
    p.add_argument("--save", type=Path, default=HERE/"sources")
    a = p.parse_args()
    collect(a.lab, a.save)
