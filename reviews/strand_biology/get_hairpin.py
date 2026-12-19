# reviews/strand_biology/get_hairpin.py
"""Obtain small public sequence-control datasets from the papers' DaRUS releases."""
import argparse
import csv
import hashlib
import json
import subprocess
import time
from collections import Counter
from datetime import datetime,timezone
from pathlib import Path

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("dest",type=Path)
p.add_argument("manifest",type=Path)
args=p.parse_args()
args.dest.mkdir(exist_ok=True,parents=True)
root="https://darus.uni-stuttgart.de/api"
groups={
    3334:((2,1),{196372:"adam_readme.pdf",195289:"adam_hm.tsv"}),
    2993:((1,0),{148702:"dukatz_readme.pdf",133712:"dukatz_r1.tsv",133707:"dukatz_r2.tsv",
                  133711:"dukatz_control.tsv"})
}


def fetch(url):
    time.sleep(1)
    return subprocess.run(["curl","--fail","--silent","--show-error","--location","--max-time","65",
                           "--max-filesize","6000000",url],stdout=subprocess.PIPE,check=True).stdout


print(datetime.now(timezone.utc))
with args.manifest.open("x") as inp:
    writer=csv.writer(inp,delimiter="\t",lineterminator="\n")
    writer.writerow(["doi","release","license","id","url","label","local","bytes","md5","sha256"])
    for dataset,(version,keys) in groups.items():
        doi=f"10.18419/darus-{dataset}"
        meta=json.loads(fetch(root+"/datasets/:persistentId/?persistentId=doi:"+doi))["data"]["latestVersion"]
        assert (meta["versionNumber"],meta["versionMinorNumber"])==version
        assert meta["license"]["name"]=="CC BY 4.0"
        files={f["dataFile"]["id"]:f["dataFile"] for f in meta["files"]}
        for key,name in keys.items():
            url=f"{root}/access/datafile/{key}"
            target=args.dest/name
            data=target.read_bytes() if target.exists() else fetch(url)
            md5=hashlib.md5(data).hexdigest()
            assert len(data)==files[key]["filesize"] and files[key]["checksum"]=={"type":"MD5","value":md5}
            sha=hashlib.sha256(data).hexdigest()
            if not target.exists():
                target.write_bytes(data)
            writer.writerow([doi,".".join(map(str,version)),"CC BY 4.0",key,url,files[key]["filename"],
                             name,len(data),md5,sha])
            print(key,name,len(data),sha)
            if name.endswith("tsv"):
                print("Read lengths",Counter(map(len,data.splitlines())).most_common(10))
print(datetime.now(timezone.utc),"complete")
