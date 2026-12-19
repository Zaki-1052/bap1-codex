# reviews/strand_biology/get_tet_initial.py
"""Fetch selected public files from Harvard Dataverse doi:10.7910/DVN/UTMEWY v1.0."""
import argparse
import csv
import hashlib
import json
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path


def get(url):
    for trial in range(3):
        time.sleep(0.8 + 3 * trial)
        try:
            with urllib.request.urlopen(url, timeout=40) as r:
                data = r.read(1_500_000)
            if len(data) == 1_500_000:
                raise ValueError(f"Refusing excessive response for {url}")
            return data
        except (TimeoutError, urllib.error.URLError) as e:
            print("Failed", url, e, flush=True)
            if trial == 2:
                raise


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("store", type=Path)
parser.add_argument("manifest", type=Path)
args = parser.parse_args()
args.store.mkdir(exist_ok=True, parents=True)
print(datetime.now(timezone.utc).isoformat(), "start", flush=True)
origin = "https://dataverse.harvard.edu/api"
data = json.loads(get(f"{origin}/datasets/:persistentId/?persistentId=doi:10.7910/DVN/UTMEWY"))
release = data["data"]["latestVersion"]
if (release["versionNumber"], release["versionMinorNumber"]) != (1, 0):
    raise ValueError("Expected release 1.0. Review new release before using.")
if release["license"]["rightsIdentifier"] != "CC0-1.0":
    raise ValueError("Review reuse terms")
files = {f["dataFile"]["id"]: f for f in release["files"]}
selected = {
    6330202: "call_hexamers.py", 6330193: "summarize.py", 6330200: "kinetics.R",
    6330215: "motifs.R", 6330210: "tet3_cells.Rmd", 6330204: "tet3_vitro.Rmd",
    6330203: "slopes.txt", 6330216: "tet3_cells.xlsx", 6330192: "tet3.xlsx",
    6330198: "tet1.xlsx", 6330205: "tet2.xlsx", 6330196: "ranks.R",
}
with args.manifest.open("x") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["id", "url", "filename", "stored_as", "bytes", "md5", "sha256"])
    for file_id, short in selected.items():
        url = f"{origin}/access/datafile/{file_id}"
        record = files[file_id]
        dest = args.store / short
        data = dest.read_bytes() if dest.exists() else get(url)
        md5 = hashlib.md5(data).hexdigest()
        sha = hashlib.sha256(data).hexdigest()
        if record["dataFile"]["filesize"] != len(data) or record["dataFile"]["checksum"] != {"type":"MD5", "value":md5}:
            raise ValueError(f"Size or checksum mismatch at {url}")
        if not dest.exists():
            dest.write_bytes(data)
        print(file_id, short, len(data), sha, flush=True)
        w.writerow([file_id, url, record["label"], short, len(data), md5, sha])
print(datetime.now(timezone.utc).isoformat(), "complete", flush=True)
