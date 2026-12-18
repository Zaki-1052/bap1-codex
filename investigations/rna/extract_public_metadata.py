#!/usr/bin/env python
# research/investigations/rna/extract_public_metadata.py
"""Parse the deposited biological sample metadata without guessing old library IDs."""
import argparse
import csv
from xml.etree import ElementTree as ET

p = argparse.ArgumentParser()
p.add_argument("xml")
p.add_argument("rna_manifest")
p.add_argument("output")
a = p.parse_args()
root = ET.parse(a.xml).getroot()
data = {}
for element in root.findall("BioSample"):
    accession = element.attrib["accession"]
    assert element.attrib["access"] == "public"
    attrs = {el.attrib["attribute_name"]: el.text for el in element.findall("./Attributes/Attribute")}
    names = [el.text for el in element.findall("./Ids/Id") if el.attrib.get("db_label") == "Sample name"]
    assert len(names) == 1
    data[accession] = {"public_name": names[0], **attrs}
with open(a.rna_manifest) as f:
    runs = list(csv.DictReader(f, delimiter="\t"))
assert len(runs) == len(data) == 24
rows = []
for run in runs:
    attrs = data[run["biosample"]]
    stage = "Early" if run["stage"] == "p12" else "Late"
    assert attrs["public_name"].startswith(f"RNAseq{stage}{run['group'].capitalize()}")
    if run["local_sample"]:
        assert run["local_sample"] == attrs["public_name"]
    rows.append({
        "accession": run["accession"], "biosample": run["biosample"],
        "public_name": attrs["public_name"], "stage": run["stage"], "condition": run["group"],
        "age_days": int(attrs["age"].lstrip("P")), "sex": attrs["sex"], "tissue": attrs["tissue"],
        "birth_date": attrs["birth_date"], "collection_date": attrs["collection_date"],
        "strain": attrs["strain"], "number_public_metadata": attrs["number"],
    })
with open(a.output, "w") as f:
    writer = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
