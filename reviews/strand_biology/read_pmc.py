# reviews/strand_biology/read_pmc.py
"""Request publicly available PMC BioC text for local reading, keep copies in scratch only."""
import argparse
import json
import re
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("scratch", type=Path)
parser.add_argument("accession", nargs="+")
args = parser.parse_args()
args.scratch.mkdir(parents=True, exist_ok=True)
for acc in args.accession:
    assert re.fullmatch(r"PMC[0-9]+", acc)
    url = f"https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_json/{acc}/unicode"
    target = args.scratch / f"{acc}.txt"
    print(datetime.now(timezone.utc).isoformat(), url, end=" ", flush=True)
    if target.exists():
        print("Available", flush=True)
        continue
    time.sleep(5)
    try:
        with urllib.request.urlopen(url, timeout=25) as response:
            raw = response.read(3_000_000)
        if len(raw) == 3_000_000:
            raise ValueError("File over size limit")
        data = json.loads(raw)[0]["documents"][0]["passages"]
        meta = data[0]["infons"]
        if (meta.get("article-id_pmc") or meta.get("article-id_pmcid")) != acc:
            raise ValueError("Accession mismatch")
        print(len(raw), meta.get("article-id_doi"), flush=True)
        with target.open("x") as out:
            for p in data:
                if p["infons"].get("section_type") == "REF": continue
                print(p["offset"], p["infons"].get("type"), p["text"].replace("\n", " "), file=out)
    except (TimeoutError, urllib.error.URLError, ValueError, KeyError, IndexError) as e:
        print("Unavailable", e, flush=True)
