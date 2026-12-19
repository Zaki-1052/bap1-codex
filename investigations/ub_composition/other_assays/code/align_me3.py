# research/investigations/ub_composition/other_assays/code/align_me3.py
"""Realign the eight public adult H3K27me3 CUT&RUN runs (H3K27me3LateCtrl1-4 / Mut1-4).

The laboratory's adult H3K27me3 BAMs are no longer on the instance (only macOS '._' stubs in
/data2/rs_256/workdir/aligned.aug10/sorted/ and bowtie2 logs in /data/rs_256/workdir/logs/).
This follows Astra's investigations/fragments/align.py recipe, which produced the adult
H2AK119ub fragment files used in the reference composition analysis:
  original archive FASTQ (size + MD5 verified) -> fastp 1.0.1 (PE adapter detection, poly-G,
  length >= 20) -> Bowtie 2.5.4 --dovetail --phred33 --seed 1 on the laboratory hard-masked mm10
  index -> Astra's `pairs` binary (outer endpoints, minimum MAPQ of both mates, proper autosomal pairs).
Differences from align.py: fastp is run without --split_by_lines chunking (one Bowtie 2 call per
library); the name-grouped Bowtie 2 output is kept as an unsorted BAM so that a second fragment
definition (read 1 MAPQ only, via samtools) can be computed from the same alignment; all outputs go
to this delegate's scratch folder. Nothing is written to Astra's folders.
"""
import argparse
import hashlib
import json
import os
import shlex
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

BIN = Path("/data2/codex/work/environments/mariner_env/bin")
INDEX = Path("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10")
PAIRS = Path("/data2/codex/work/retained/fragments/pairs")  # Astra's compiled pairs.cpp, executed read-only
META = Path("/data2/codex/research/investigations/fragments/results/public_metadata.tsv")
SCRATCH = Path("/data2/codex/work/scratch/opus/other_assays")
WORKDIR = SCRATCH / "align"
FRAGS = SCRATCH / "fragments"
RECORDS = Path("/data2/codex/research/investigations/ub_composition/other_assays/results/align_records")
FRAG = np.dtype(dict(names=['left', 'span', 'ch', 'mapq', 'fwd_r1'], formats=['<u4', '<u2', 'u1', 'u1', 'u1'],
                     offsets=[0, 4, 6, 7, 8], itemsize=12))
METRICS = ['all_pairs', 'proper', 'autosomes', 'mapq30', 'sex_x', 'sex_y', 'disagree_tlen']
LAB_FAI = Path(str(INDEX) + ".fa.fai")


def log(*a):
    print(datetime.now(timezone.utc).isoformat(), *a, flush=True)


def run(cmd, **kw):
    cmd = list(map(str, cmd))
    log(shlex.join(cmd))
    return subprocess.run(cmd, check=True, **kw)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def fetch(dest, url, size, digest):
    assert url.startswith(("https://sra-pub-src-1.s3.amazonaws.com/", "https://sra-pub-src-2.s3.amazonaws.com/"))
    if not dest.exists() or dest.stat().st_size != size:
        run(["curl", "--fail", "--location", "--silent", "--show-error", "--retry", "5", "--retry-connrefused",
             "--continue-at", "-", "--connect-timeout", "30", "--max-time", "7200", "--output", dest, url])
    got = md5(dest)
    if dest.stat().st_size != size or got != digest:
        raise RuntimeError(f"checksum mismatch {dest} {dest.stat().st_size} {size} {got} {digest}")
    log(dest.name, "verified", size, got)


def process(r, threads):
    run_id = r.run_accession
    done = RECORDS / f"{run_id}_complete.json"
    dest = FRAGS / f"{run_id}.parquet"
    if done.exists() and dest.exists():
        prior = json.loads(done.read_text())
        assert prior["sha256"] == sha256(dest)
        log("verified previous output", run_id)
        return
    if done.exists():
        # The record survives but the parquet was removed (this happened on 2026-12-19). Regenerate and
        # compare the new hash with the recorded one at the end.
        log("record present but parquet missing; regenerating", run_id)
    assert r.filename1 == r.public_name + "R1.fastq.gz" and r.filename2 == r.public_name + "R2.fastq.gz"
    assert r.tissue == "cerebellum" and r.library_layout == "PAIRED" and "CUT&RUN" in r.comment
    folder = WORKDIR / run_id
    folder.mkdir(parents=True, exist_ok=True)
    fq = [folder / "in1.fq.gz", folder / "in2.fq.gz"]
    bam = folder / "aligned.bam"
    packed = folder / "pairs.bin"
    if not ((folder / "bowtie2.done").exists() and bam.exists()):
        for i in (1, 2):
            fetch(fq[i - 1], getattr(r, f"url{i}"), int(getattr(r, f"size{i}")), getattr(r, f"md5{i}"))
        info = folder / "fastp.json"
        run([BIN / "fastp", "-i", fq[0], "-I", fq[1], "-o", folder / "trim1.fq.gz", "-O", folder / "trim2.fq.gz",
             "--thread", str(min(threads, 4)), "--length_required", "20", "--detect_adapter_for_pe",
             "--trim_poly_g", "--compression", "1", "--json", info, "--html", folder / "fastp.html"])
        qc = json.loads(info.read_text())
        before = qc["summary"]["before_filtering"]
        assert before["total_reads"] == 2 * int(r.spots) and before["total_bases"] == int(r.bases), before
        for f in fq:
            f.unlink()
        bt = [BIN / "bowtie2", "-p", threads, "--dovetail", "--phred33", "--seed", 1, "-x", INDEX,
              "-1", folder / "trim1.fq.gz", "-2", folder / "trim2.fq.gz"]
        sv = [BIN / "samtools", "view", "-b", "-1", "-o", bam, "-"]
        log(shlex.join(map(str, bt)), "|", shlex.join(map(str, sv)))
        with open(folder / "bowtie2.log", "w") as err:
            p1 = subprocess.Popen(list(map(str, bt)), stdout=subprocess.PIPE, stderr=err)
            p2 = subprocess.run(list(map(str, sv)), stdin=p1.stdout)
            p1.stdout.close()
            c1 = p1.wait()
        if c1 != 0 or p2.returncode != 0:
            raise RuntimeError(f"alignment failed {run_id} {c1} {p2.returncode}")
        (folder / "bowtie2.done").write_text("ok\n")
        for f in ["trim1.fq.gz", "trim2.fq.gz"]:
            (folder / f).unlink()
    q = subprocess.run([str(PAIRS), str(bam), str(packed)], stdout=subprocess.PIPE, text=True, check=True)
    counts = dict(zip(METRICS, map(int, q.stdout.split())))
    frag = np.fromfile(packed, FRAG)
    assert len(frag) == counts["autosomes"] and (frag["mapq"] >= 30).sum() == counts["mapq30"]
    assert (frag["ch"] >= 1).all() and (frag["ch"] <= 19).all()
    order = np.lexsort(tuple(frag[k] for k in ['fwd_r1', 'mapq', 'span', 'left', 'ch']))
    frag = frag[order]
    FRAGS.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.table({k: frag[k] for k in ['ch', 'left', 'span', 'mapq', 'fwd_r1']}), dest,
                   compression='zstd', use_dictionary=['ch', 'span', 'mapq', 'fwd_r1'])
    qc = json.loads((folder / "fastp.json").read_text())
    stats = dict(accession=run_id, label=r.public_name, raw_pairs=int(r.spots),
                 fastp_pairs=qc["summary"]["after_filtering"]["total_reads"] // 2, **counts,
                 median_length=float(np.median(frag["span"])), sha256=sha256(dest),
                 bowtie2_log=(folder / "bowtie2.log").read_text())
    assert counts["all_pairs"] == stats["fastp_pairs"], (counts, stats["fastp_pairs"])
    RECORDS.mkdir(parents=True, exist_ok=True)
    if done.exists():
        prior = json.loads(done.read_text())
        if prior["sha256"] != stats["sha256"]:
            (RECORDS / f"{run_id}_regenerated.json").write_text(json.dumps(stats, indent=2))
            raise RuntimeError(f"regenerated parquet differs from the recorded one for {run_id}")
        log("regenerated parquet matches the recorded sha256", run_id)
    done.write_text(json.dumps(stats, indent=2))
    packed.unlink()
    log("complete", run_id, counts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--accessions", nargs="*")
    a = ap.parse_args()
    assert 1 <= a.threads <= 8
    meta = pd.read_csv(META, sep="\t", dtype=str)
    rows = meta[meta.public_name.str.match(r"^H3K27me3Late(Ctrl|Mut)\d$")].sort_values("public_name")
    assert len(rows) == 8, rows.public_name.tolist()
    if a.accessions:
        rows = rows[rows.run_accession.isin(a.accessions)]
    for cmd in [[BIN / "bowtie2", "--version"], [BIN / "fastp", "--version"], [BIN / "samtools", "--version"]]:
        subprocess.run(list(map(str, cmd)), check=True)
    log("pairs binary", sha256(PAIRS), "index", INDEX)
    for r in rows.itertuples():
        process(r, a.threads)


if __name__ == "__main__":
    main()
