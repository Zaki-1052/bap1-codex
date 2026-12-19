# reviews/paper_supplement/check_inputs.py
"""Compare the local supplementary evidence against the active laboratory files."""
from pathlib import Path
import csv
from datetime import datetime, timezone
import hashlib
import sys

folder = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
print(datetime.now(timezone.utc).isoformat())
unique = {}
for path in [folder/"inputs.tsv", folder/"stage_inputs.tsv", folder/"scope_inputs.tsv"]:
    with path.open() as handle:
        for row in csv.DictReader(handle,delimiter="\t"):
            assert unique.setdefault(row["path"],row["sha256"]) == row["sha256"]
changed = 0
for name,digest in unique.items():
    h = hashlib.sha256(Path(name).read_bytes()).hexdigest()
    if h != digest:
        print("Changed:",name,"archived",digest,"current",h)
        changed += 1
print("Verified SHA-256 for",len(unique)-changed,"of",len(unique),"distinct laboratory source files.")
assert not changed
