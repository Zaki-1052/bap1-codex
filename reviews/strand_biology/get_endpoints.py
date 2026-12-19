# reviews/strand_biology/get_endpoints.py
"""Download the preselected public GSE159205 and GSE199083 calls and matching CGI annotation."""
import argparse
import csv
import gzip
import hashlib
import io
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path


def get(url, max_bytes=1_500_000):
    time.sleep(1)
    return subprocess.run(["curl", "--fail", "--silent", "--show-error", "--location",
                           "--max-time", "90", "--max-filesize", str(max_bytes), url],
                          stdout=subprocess.PIPE, check=True).stdout


def fetch(url, path, size, md5=None):
    raw = path.read_bytes() if path.exists() else get(url, size + 8)
    sha = hashlib.sha256(raw).hexdigest()
    print(path.name, len(raw), sha, flush=True)
    if len(raw) != size or (md5 and hashlib.md5(raw).hexdigest() != md5):
        raise ValueError(f"Size or checksum mismatch at {url}")
    if path.name.endswith("gz"):
        # Consume to EOF to check gzip CRC.
        with gzip.GzipFile(fileobj=io.BytesIO(raw)) as f:
            while f.read(1_048_576):
                pass
    if not path.exists():
        path.write_bytes(raw)
    return [url, path.name, size, sha]


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("store", type=Path)
parser.add_argument("manifest", type=Path)
args = parser.parse_args()
args.store.mkdir(parents=True, exist_ok=True)
print(datetime.now(timezone.utc).isoformat(), "start", flush=True)
ftp = "https://ftp.ncbi.nlm.nih.gov/geo"
specs = {
    "GSE159205": ("WGBS", {"Dox_6h": 6, "Dox_18h": 18}, ""),
    "GSE199083": ("ACE", {"Ctr_0h": 0, "Dox_12h": 12}, "_5hmC"),
}
with args.manifest.open("x") as output:
    tsv = csv.writer(output, delimiter="\t", lineterminator="\n")
    tsv.writerow(["study","assay","hour","rep","gsm","url","name","bytes","sha256"])
    for file_id, local, size, md5 in [
        (6330191,"CpG_Il_mm10.bed",482570,"ddb481a41cd68cf6689fa7fa6dfdd201"),
        (6330212,"classify_CGI.py",914,"f78ed7ae3debdd46b2c16c1395162f53"),
    ]:
        url = f"https://dataverse.harvard.edu/api/access/datafile/{file_id}"
        tsv.writerow(["doi:10.7910/DVN/UTMEWY","reference","","","",*fetch(url,args.store/local,size,md5)])
    for series, (assay, timepoints, suffix) in specs.items():
        ls = get(f"{ftp}/series/{series[:-3]}nnn/{series}/suppl/filelist.txt")
        listing = csv.DictReader(ls.decode().splitlines(), delimiter="\t")
        names = {x["Name"]:int(x["Size"]) for x in listing if x["#Archive/File"] == "File"}
        for text, hour in timepoints.items():
            for rep in "ABC":
                title = f"ESC_TET_TKO_TET3_{text}_{rep}{suffix}"
                name, = [n for n in names if n.endswith(f"_{title}.txt.gz")]
                gsm = name.split("_")[0]
                url = f"{ftp}/samples/{gsm[:-3]}nnn/{gsm}/suppl/{name}"
                soft = get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}&targ=self&form=text&view=full")
                checked = [v.strip() for v in soft.decode().splitlines() if v.startswith(
                    ("!Sample_title =", "!Sample_supplementary_file_", "!Sample_data_processing ="))]
                print(gsm, *checked, sep="\n", flush=True)
                if not any(name in x for x in checked) or not any("GRCm38" in x for x in checked):
                    raise ValueError(f"Unexpected {gsm} processing or filename")
                tsv.writerow([series,assay,hour,rep,gsm,*fetch(url,args.store/name,names[name])])
                output.flush()
print(datetime.now(timezone.utc).isoformat(), "complete", flush=True)
