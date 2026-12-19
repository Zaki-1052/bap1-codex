# research/investigations/ub_composition/other_assays/code/bam_pairs.py
"""Convert a coordinate-sorted laboratory BAM to the pairs.cpp fragment parquet layout.

samtools collate (name grouping) -> Astra's `pairs` binary (outer endpoints, minimum mate MAPQ,
proper autosomal pairs) -> parquet with columns ch, left, span, mapq, fwd_r1. This is the
fragment definition of the reference adult H2AK119ub composition run. Outputs go to this
delegate's scratch folder; the metrics JSON goes to results/bam_pairs_records/.
"""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

SAMTOOLS = "/data2/codex/work/environments/mariner_env/bin/samtools"
PAIRS = "/data2/codex/work/retained/fragments/pairs"
SCRATCH = Path("/data2/codex/work/scratch/opus/other_assays")
RECORDS = Path("/data2/codex/research/investigations/ub_composition/other_assays/results/bam_pairs_records")
FRAG = np.dtype(dict(names=['left', 'span', 'ch', 'mapq', 'fwd_r1'], formats=['<u4', '<u2', 'u1', 'u1', 'u1'],
                     offsets=[0, 4, 6, 7, 8], itemsize=12))
METRICS = ['all_pairs', 'proper', 'autosomes', 'mapq30', 'sex_x', 'sex_y', 'disagree_tlen']


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def convert(sample, bam, threads):
    out = SCRATCH / "fragments" / f"{sample}.parquet"
    rec_path = RECORDS / f"{sample}.json"
    if rec_path.exists() and out.exists() and json.loads(rec_path.read_text())["sha256"] == sha256(out):
        print("verified previous", sample, flush=True)
        return
    tmp = SCRATCH / "collate" / sample
    tmp.parent.mkdir(parents=True, exist_ok=True)
    packed = SCRATCH / "collate" / f"{sample}.bin"
    col = subprocess.Popen([SAMTOOLS, "collate", "-O", "-u", "-@", str(threads), str(bam), str(tmp)],
                           stdout=subprocess.PIPE)
    q = subprocess.run([PAIRS, "-", str(packed)], stdin=col.stdout, stdout=subprocess.PIPE, text=True)
    col.stdout.close()
    if col.wait() != 0 or q.returncode != 0:
        raise RuntimeError(f"collate/pairs failed for {sample}")
    counts = dict(zip(METRICS, map(int, q.stdout.split())))
    frag = np.fromfile(packed, FRAG)
    assert len(frag) == counts["autosomes"] and (frag["mapq"] >= 30).sum() == counts["mapq30"]
    order = np.lexsort(tuple(frag[k] for k in ['fwd_r1', 'mapq', 'span', 'left', 'ch']))
    frag = frag[order]
    out.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.table({k: frag[k] for k in ['ch', 'left', 'span', 'mapq', 'fwd_r1']}), out,
                   compression='zstd', use_dictionary=['ch', 'span', 'mapq', 'fwd_r1'])
    packed.unlink()
    RECORDS.mkdir(parents=True, exist_ok=True)
    rec = dict(sample=sample, bam=str(bam), bam_bytes=Path(bam).stat().st_size, **counts,
               median_length=float(np.median(frag["span"])), sha256=sha256(out))
    rec_path.write_text(json.dumps(rec, indent=2))
    print(json.dumps(rec), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", nargs="+", required=True, help="sample=bam")
    ap.add_argument("--threads", type=int, default=2)
    a = ap.parse_args()
    for item in a.pairs:
        sample, bam = item.split("=", 1)
        convert(sample, bam, a.threads)


if __name__ == "__main__":
    main()
