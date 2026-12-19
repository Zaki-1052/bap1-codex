# reviews/strand_biology/read_xml.py
"""Retrieve open-access reading copies from public PMC storage. Preserve IDs and file fingerprints."""
import argparse
import hashlib
import re
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("scratch", type=Path)
parser.add_argument("accession", nargs="+")
args = parser.parse_args()
args.scratch.mkdir(parents=True, exist_ok=True)
for acc in args.accession:
    assert re.fullmatch(r"PMC[0-9]+", acc)
    url = f"https://pmc-oa-opendata.s3.amazonaws.com/{acc}.1/{acc}.1.xml"
    target = args.scratch / f"{acc}.txt"
    print(datetime.now(timezone.utc).isoformat(),url,end=" ",flush=True)
    if target.exists():
        print("Available",flush=True)
        continue
    time.sleep(1)
    try:
        with urllib.request.urlopen(url, timeout=20) as response:
            raw = response.read(2_500_000)
        if len(raw)==2_500_000:
            raise ValueError("Size limit")
        root = ET.fromstring(raw)
        ids = {x.attrib.get("pub-id-type"):x.text for x in root.findall("./front/article-meta/article-id")}
        assert acc in ids.values() or acc[3:] in ids.values(), ids
        print(len(raw), hashlib.sha256(raw).hexdigest(), ids.get("doi"), ids.get("pmid"),flush=True)
        with target.open("x") as out:
            for loc in ("./front/article-meta/title-group/article-title","./front/article-meta/abstract//p",
                        "./body//title","./body//p"):
                for elem in root.findall(loc):
                    print(" ".join("".join(elem.itertext()).split()),file=out)
    except (TimeoutError, urllib.error.URLError, ValueError, ET.ParseError) as e:
        print("Unavailable",e,flush=True)
