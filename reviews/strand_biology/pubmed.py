# reviews/strand_biology/pubmed.py
"""Write a deduplicated PubMed citation table for a focused literature review."""
import argparse
import csv
import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path


def fetch(endpoint, **params):
    query = urllib.parse.urlencode({"db": "pubmed", "retmode": "json", **params})
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{endpoint}.fcgi?{query}"
    for trial in range(3):
        time.sleep(1 + trial * 3)
        try:
            with urllib.request.urlopen(url, timeout=40) as response:
                data = json.load(response)
                if "error" in data:
                    raise ValueError(data["error"])
                return data
        except (TimeoutError, urllib.error.URLError, ValueError) as error:
            print(f"Request {endpoint} failed, attempt {trial+1}: {error}", flush=True)
            if trial == 2:
                raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="new directory for citation list and query mappings")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    print("Started UTC", datetime.now(timezone.utc).isoformat(), flush=True)
    identifiers = {}
    translations = {}
    with Path(__file__).with_name("pubmed_queries.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tag = row["tag"]
            hit = fetch("esearch", term=row["query"], retmax=800)["esearchresult"]
            print(tag, hit["count"], "records", hit.get("warninglist", ""), hit.get("errorlist", ""), flush=True)
            if len(hit["idlist"]) != int(hit["count"]):
                raise ValueError("Increase retmax after checking query size")
            translations[tag] = hit.get("querytranslation")
            for uid in hit["idlist"]:
                identifiers.setdefault(uid, []).append(tag)
    (args.out / "translations.json").write_text(json.dumps(translations, indent=2) + "\n")
    print(len(identifiers), "unique citations", flush=True)
    with (args.out / "citations.tsv").open("w") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["pmid", "tags", "date", "author", "journal", "doi", "pmcid", "title"])
        for start in range(0, len(identifiers), 75):
            uids = list(identifiers)[start:start+75]
            records = fetch("esummary", id=",".join(uids))["result"]
            for uid in uids:
                r = records[uid]
                ids = {item["idtype"]: item["value"] for item in r["articleids"]}
                writer.writerow([uid, ",".join(identifiers[uid]), r["pubdate"],
                                 r["authors"][0]["name"] if r["authors"] else "",
                                 r["source"], ids.get("doi", ""), ids.get("pmc", ""), r["title"]])
    print("Completed UTC", datetime.now(timezone.utc).isoformat())


if __name__ == "__main__":
    main()
