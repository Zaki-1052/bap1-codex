#!/usr/bin/env python
# research/investigations/rna/extract_original_fastqs.py
"""Extract NCBI original-file URLs and MD5 checksums from public SRA XML."""
import argparse
import csv
from xml.etree import ElementTree as ET

p = argparse.ArgumentParser()
p.add_argument("xml")
p.add_argument("output")
args = p.parse_args()
root = ET.parse(args.xml).getroot()
rows = []
for run in root.iter("RUN"):
    files = [x.attrib for x in run.findall(".//SRAFile") if x.attrib.get("supertype") == "Original"]
    files.sort(key=lambda x: x["filename"])
    assert len(files) == 2
    assert files[0]["filename"].endswith("R1.fastq.gz")
    assert files[1]["filename"].endswith("R2.fastq.gz")
    assert files[0]["filename"][:-len("R1.fastq.gz")] == files[1]["filename"][:-len("R2.fastq.gz")]
    rows.append({
        "accession": run.attrib["accession"], "read_count": int(run.attrib["total_spots"]),
        "file1": files[0]["filename"], "file2": files[1]["filename"],
        "url1": files[0].get("url", ""), "url2": files[1].get("url", ""),
        "size1": int(files[0]["size"]), "size2": int(files[1]["size"]),
        "md5_1": files[0]["md5"], "md5_2": files[1]["md5"],
    })
assert len(rows) == len({row["accession"] for row in rows}) == 24
with open(args.output, "w") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
