# reviews/strand_biology/references.py
"""Resolve article identifiers and metadata for the selected reading list using PubMed."""
import csv
from datetime import datetime, timezone
from pathlib import Path
import sys
from pubmed import fetch

rows=list(csv.DictReader(Path(__file__).with_name("literature_selection.tsv").open(),delimiter="\t"))
ids=[r["pmid"] for r in rows]
assert len(ids)==len(set(ids))
print(datetime.now(timezone.utc))
source=fetch("esummary",id=",".join(ids))["result"]
with Path(sys.argv[1]).open("x") as f:
    table=csv.writer(f,delimiter="\t",lineterminator="\n")
    table.writerow(["pmid","pmcid","doi","url","author","journal","pubdate","title","study_type","topic","evidence"])
    for row in rows:
        item=source[row["pmid"]]
        keys={k["idtype"]:k["value"] for k in item["articleids"]}
        doi=keys["doi"]
        print(row["pmid"],doi,item["authors"][0]["name"],item["source"],item["pubdate"])
        table.writerow([row["pmid"],keys.get("pmc",""),doi,"https://doi.org/"+doi,
                        item["authors"][0]["name"],item["source"],item["pubdate"],item["title"],
                        row["study_type"],row["topic"],row["evidence"]])
print(datetime.now(timezone.utc),"complete")
