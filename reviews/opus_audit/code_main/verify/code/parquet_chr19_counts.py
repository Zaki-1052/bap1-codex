# research/reviews/opus_audit/code_main/verify/code/parquet_chr19_counts.py
"""CM-F1 check: chr19 row counts and kept fraction of the Opus fragment parquets versus all-pair
parquets built by other routes (Astra original/, other_assays scratch, polycomb bam_fragments).
Also whole-file row ratio. Usage: python parquet_chr19_counts.py OUT.tsv"""
import sys
from datetime import datetime, timezone
from pathlib import Path
import pyarrow.parquet as pq
import pyarrow.compute as pc
import pandas as pd

OPUS = Path("/data2/codex/work/retained/opus/fragments")
REFS = [Path("/data2/codex/work/retained/fragments/original"),
        Path("/data2/codex/work/scratch/opus/other_assays/fragments"),
        Path("/data2/codex/work/retained/polycomb/bam_fragments")]
RING = {"RING1B_260810_1_ctrl": None}  # RING1B names differ between routes; whole-file ratio only where names match

def chr19(path):
    t = pq.read_table(path, columns=["ch"])
    return int(pc.sum(pc.equal(t["ch"], 19)).as_py()), t.num_rows

print("start", datetime.now(timezone.utc).isoformat(), flush=True)
rows = []
for f in sorted(OPUS.glob("*Early*.parquet")):
    ref = next((r / f.name for r in REFS if (r / f.name).exists()), None)
    if ref is None:
        continue
    o19, on = chr19(f)
    r19, rn = chr19(ref)
    rows.append({"library": f.stem, "ref": str(ref), "opus_chr19": o19, "ref_chr19": r19,
                 "frac_chr19": o19 / r19, "opus_rows": on, "ref_rows": rn, "frac_all": on / rn})
df = pd.DataFrame(rows)
df.to_csv(sys.argv[1], sep="\t", index=False)
print(df.to_string())
print("end", datetime.now(timezone.utc).isoformat())
