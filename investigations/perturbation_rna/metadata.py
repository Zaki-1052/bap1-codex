#!/usr/bin/env python
# research/investigations/perturbation_rna/metadata.py
"""Recover public source object checksums and explicit experiment labels."""
import hashlib
import os
from pathlib import Path
import re
import time
import xml.etree.ElementTree as ET

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
RESULT = HERE / "results"
SOURCE = HERE.parent / "nuclear/results/external_runs.tsv.gz"


def group(row):
    """Return explicit, independently documented assay, stage and target labels."""
    title = row.title
    mate = re.search(r", rep(\d+)$", title)
    if mate is None:
        raise ValueError(title)
    rep = int(mate.group(1))
    if ", FANS, IVE+day8," in title:
        condition = {"ctrl": "ctrl", "etv1 KD": "etv1",
                     "top1-2b KD": "top1_2b", "slc8a1 eKD": "slc8a1"}
        return "FANS", condition[title.split(", ")[1]], rep
    if ", syncTRAP, IVE+day8, rep" in title:
        return "TRAP_KD", {"ctrl": "ctrl", "brd4 KD": "brd4"}[title.split(", ")[1]], rep
    if ", syncTRAP, IVE+day" in title and ", CD1-P" in title:
        assert ", ctrl," in title
        return "TRAP_CD1", "d4" if "CD1-P10" in title else "d8", rep
    return "other", "other", rep


def efetch(runs, out):
    if not out.is_file():
        for attempt in range(5):
            try:
                response = requests.get(
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                    params={"db": "sra", "retmode": "xml", "id": ",".join(runs)},
                    timeout=(15, 90))
                response.raise_for_status()
                root = ET.fromstring(response.content)
                assert len(list(root.iter("RUN"))) == len(runs)
                out.write_bytes(response.content)
                break
            except (AssertionError, requests.RequestException, ET.ParseError) as error:
                print("fetch error", attempt, str(error), flush=True)
                if attempt == 4:
                    raise
                time.sleep(3 + 3 * attempt)
    print(out.name, hashlib.sha256(out.read_bytes()).hexdigest(), flush=True)
    return ET.parse(out)


def main():
    metadata = pd.read_table(SOURCE)
    metadata = metadata.loc[metadata.series.eq("GSE339044")].copy()
    groups = pd.DataFrame([group(row) for row in metadata.itertuples(index=False)],
                          index=metadata.index, columns=["assay", "condition", "rep"])
    metadata = pd.concat([metadata, groups], axis=1)
    metadata = metadata.loc[~metadata.assay.eq("other")].sort_values(
        ["assay", "condition", "rep"])
    assert metadata.run_accession.is_unique
    assert metadata.sample_accession.is_unique
    files = []
    for i in range(0, len(metadata), 20):
        part = metadata.iloc[i:i + 20]
        root = efetch(part.run_accession.tolist(), RESULT / f"sra_part{i//20}.xml")
        for item in root.findall(".//EXPERIMENT_PACKAGE"):
            sample = item.findtext("./SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']")
            for run in item.findall("./RUN_SET/RUN"):
                accession = run.attrib["accession"]
                row = dict(run_accession=accession, sample_check=sample,
                           spots=int(run.attrib["total_spots"]),
                           bases=int(run.attrib["total_bases"]))
                objects = [entry.attrib for entry in run.iter("SRAFile")]
                originals = sorted((item for item in objects if item.get("supertype") == "Original"),
                                   key=lambda item: item["filename"])
                row["n_originals"] = len(originals)
                for j, obj in enumerate(originals, 1):
                    for key in ("filename", "md5", "size", "url"):
                        row[f"{key}{j}"] = obj.get(key, "")
                norm = [item for item in objects if item.get("semantic_name") == "SRA Normalized"]
                assert len(norm) == 1
                for key in ("filename", "md5", "size", "url"):
                    row[f"archive_{key}"] = norm[0].get(key, "")
                files.append(row)
    out = metadata.merge(pd.DataFrame(files), on="run_accession", validate="one_to_one")
    assert len(out) == len(metadata)
    assert out.sample_check.eq(out.sample_accession).all()
    assert out.read_count.eq(out.spots).all()
    assert out.base_count.eq(out.bases).all()
    assert out.library_layout.eq("PAIRED").all()
    print(out.groupby(["assay", "condition"]).size().to_string())
    print(out[["run_accession", "n_originals", "filename1", "filename2", "size1", "size2"]].to_string(index=False))
    out.to_csv(RESULT / "sample_manifest.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
