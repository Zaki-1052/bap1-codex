#!/usr/bin/env python
# research/investigations/perturbation_rna/align.py
"""Audit each public paired RNA library and count annotated exons with STAR.

Use the read-only lab mm10 GENCODE M10 STAR index to compare with Bap1.
Retain all three STAR GeneCounts strand columns and mapping QC.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import shlex
import subprocess
import sys
import signal
import time

import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "results"
LOGS = HERE / "logs"
SCRATCH = Path(os.environ["WORK"]) / "scratch/perturbation_rna"
LAB = Path("/home/ubuntu/miniconda3/envs/te_analysis")
CONDA = Path("/home/ubuntu/miniconda3/bin/conda")
ENV = [CONDA, "run", "--no-capture-output", "--prefix", LAB]
INDEX = Path("/data2/rs_256/rnaseq/mouse/index")


def report(*args):
    print(datetime.now(timezone.utc).isoformat(), *args, flush=True)


def verify_file(path, size, digest):
    if path.is_file() and path.stat().st_size == size:
        with path.open("rb") as stream:
            return hashlib.file_digest(stream, "md5").hexdigest() == digest
    return False


def retrieve(path, url, size, digest, log):
    if path.exists() and path.stat().st_size > size:
        raise RuntimeError(f"{path} is larger than declared size")
    if not verify_file(path, size, digest):
        if path.exists() and path.stat().st_size == size:
            # Full-length checksum failure requires redownload.
            path.unlink()
        command = ["curl", "--fail", "--silent", "--show-error", "--location",
                   "--retry", "2", "--retry-connrefused", "--connect-timeout", "30",
                   "--continue-at", "-", "--max-time", "3600",
                   "--speed-limit", "200000", "--speed-time", "60",
                   "--output", str(path), url]
        print(" ".join(command), file=log, flush=True)
        subprocess.run(command, stdout=log, stderr=log, check=True)
        if not verify_file(path, size, digest):
            raise RuntimeError(f"File checksum or size mismatch: {path}")
    print(path.name, size, digest, file=log, flush=True)


def ena_pair(row, folder, log):
    paths = [folder / f"ena_R{mate}.fastq.gz" for mate in (1, 2)]
    urls = row.fastq_ftp.split(";")
    sizes = [int(value) for value in row.fastq_bytes.split(";")]
    checksums = row.fastq_md5.split(";")
    if not (len(urls) == len(sizes) == len(checksums) == 2):
        raise ValueError(row.run_accession)
    for i in range(2):
        assert urls[i].startswith("ftp.sra.ebi.ac.uk/")
        assert urls[i].endswith(f"{row.run_accession}_{i+1}.fastq.gz")
    with ThreadPoolExecutor(2) as workers:
        jobs = [workers.submit(retrieve, path, "https://" + url, size, md5, log)
                for path, url, size, md5 in zip(paths, urls, sizes, checksums)]
        for job in jobs:
            job.result()
    return paths


def fasterq_spots(archive, paths, folder, row, log, decoder="fasterq", first_spot=1, last_spot=None):
    """Decode normalized SRA with a checked pair stream and two lossless gzip writers."""
    split = Path(os.environ["WORK"]) / "retained/perturbation_rna/split_spots"
    if not split.exists():
        raise FileNotFoundError(split)
    for old in folder.glob("fasterq.tmp.*"):
        if old.is_dir():
            shutil.rmtree(old)
    if decoder == "fasterq":
        command = [*ENV, "fasterq-dump", archive, "--split-spot", "--stdout",
                   "--seq-defline", "@$ac.$si/$ri", "--qual-defline", "+",
                   "--skip-technical", "--threads", "2", "--temp", folder,
                   "--disk-limit", "9663676416", "--disk-limit-tmp", "9663676416"]
    elif decoder == "legacy":
        command = [*ENV, "fastq-dump", "--split-spot", "--skip-technical",
                   "--stdout", "--readids"]
        if last_spot is not None:
            command.extend(["--minSpotId", str(first_spot), "--maxSpotId", str(last_spot)])
        command.append(archive)
    else:
        raise ValueError(decoder)
    print(repr([str(value) for value in command]), file=log, flush=True)
    outputs = []
    compressors = []
    processes = []
    report_file = folder / "full_fastq_qc.json"
    successful = False
    def interrupted(signum, frame):
        raise SystemExit(128 + signum)
    previous_sigterm = signal.signal(signal.SIGTERM, interrupted)
    try:
        for path in paths:
            handle = path.open("wb")
            outputs.append(handle)
            compressor = subprocess.Popen([*ENV, "pigz", "-1", "-p", "1", "-c"],
                            stdin=subprocess.PIPE, stdout=handle, stderr=log, cwd=folder, start_new_session=True)
            compressors.append(compressor)
            processes.append(compressor)
        decode = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log, cwd=folder, start_new_session=True)
        processes.append(decode)
        pipe_fds = tuple(proc.stdin.fileno() for proc in compressors)
        expected_pairs = int(row.spots) if last_spot is None else last_spot - first_spot + 1
        expected_bases = int(row.bases) if last_spot is None else 0
        splitter_command = [split, *(f"/dev/fd/{fd}" for fd in pipe_fds),
                            str(expected_pairs), str(expected_bases), str(first_spot)]
        with report_file.open("w") as out:
            splitter = subprocess.Popen(splitter_command, stdin=decode.stdout, stdout=out,
                        stderr=log, cwd=folder, pass_fds=pipe_fds, start_new_session=True)
            processes.append(splitter)
            decode.stdout.close()
            for proc in compressors:
                proc.stdin.close()
            # A valid archive occasionally stalls while the toolkit writes
            # temporary FASTQ chunks. Detect stagnant outputs and terminate
            # only these owned child process groups before retrying.
            previous = None
            last_progress = time.monotonic()
            while True:
                statuses = [proc.poll() for proc in processes]
                if all(status is not None for status in statuses):
                    break
                if any(status is not None and status != 0 for status in statuses):
                    raise RuntimeError(f"{decoder} pipeline statuses {statuses}")
                tracked = list(paths) + list(folder.glob("fasterq.tmp.*/*"))
                signature = []
                for path in tracked:
                    try:
                        state = path.stat()
                        signature.append((str(path), state.st_size, state.st_mtime_ns))
                    except FileNotFoundError:
                        pass
                signature = tuple(sorted(signature))
                if signature != previous:
                    previous = signature
                    last_progress = time.monotonic()
                elif time.monotonic() - last_progress > 240:
                    raise RuntimeError(f"{decoder} decode stalled: no output or temporary-file progress >240s")
                time.sleep(5)
        if any(statuses):
            raise RuntimeError(f"{decoder}/split/compress statuses {statuses}")
        value = json.loads(report_file.read_text())
        assert value["pairs"] == expected_pairs
        if expected_bases:
            assert value["bases_R1"] + value["bases_R2"] == expected_bases
        print(value, file=log, flush=True)
        successful = True
        return value
    finally:
        if not successful:
            for process in processes:
                try:
                    os.killpg(process.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
            for process in processes:
                if process.poll() is None:
                    try:
                        process.wait(timeout=20)
                    except subprocess.TimeoutExpired:
                        try:
                            os.killpg(process.pid, signal.SIGKILL)
                        except ProcessLookupError:
                            pass
                        process.wait()
        for handle in outputs:
            handle.close()
        signal.signal(signal.SIGTERM, previous_sigterm)


def sha256_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def chunked_legacy(archive, paths, folder, row, log, chunk_size=5_000_000):
    """Decode consecutive source spot ranges with independent verified checkpoints."""
    chunk_dir = folder / "legacy_chunks"
    chunk_dir.mkdir(exist_ok=True)
    summary = dict(pairs=0, bases_R1=0, bases_R2=0,
                   q30_bases_R1=0, q30_bases_R2=0, lengths_R1={}, lengths_R2={})
    chunks = []
    for first in range(1, int(row.spots)+1, chunk_size):
        last = min(first + chunk_size - 1, int(row.spots))
        stem = f"spots_{first}_{last}"
        mates = [chunk_dir / f"{stem}_R{n}.fastq.gz" for n in (1,2)]
        marker = chunk_dir / f"{stem}.json"
        if marker.is_file():
            saved = json.loads(marker.read_text())
            assert saved["archive_md5"] == row.archive_md5
            assert saved["first"] == first and saved["last"] == last
            for path in mates:
                assert sha256_file(path) == saved["hashes"][path.name]
            qc = saved["qc"]
            print("Reused verified legacy spot range", first, last, file=log, flush=True)
        else:
            print("Decoding legacy spot range", first, last, file=log, flush=True)
            qc = fasterq_spots(archive, mates, folder, row, log, "legacy", first, last)
            saved = dict(archive_md5=row.archive_md5, first=first, last=last, qc=qc,
                         hashes={path.name:sha256_file(path) for path in mates})
            temporary = marker.with_suffix(".partial")
            temporary.write_text(json.dumps(saved, indent=2))
            temporary.replace(marker)
            print("Verified legacy range", first, last, saved["hashes"], file=log, flush=True)
        assert qc["pairs"] == last-first+1
        chunks.append(saved)
        for key in ("pairs","bases_R1","bases_R2","q30_bases_R1","q30_bases_R2"):
            summary[key] += int(qc[key])
        for key in ("lengths_R1","lengths_R2"):
            for length,n in qc[key].items():
                summary[key][length] = summary[key].get(length,0)+int(n)
    assert summary["pairs"] == row.spots
    assert summary["bases_R1"] + summary["bases_R2"] == row.bases
    for mate,path in zip((1,2),paths):
        partial=path.with_suffix(".partial")
        with partial.open("wb") as destination:
            for chunk in chunks:
                source=chunk_dir/f"spots_{chunk['first']}_{chunk['last']}_R{mate}.fastq.gz"
                with source.open("rb") as handle:
                    shutil.copyfileobj(handle,destination,length=8*1024*1024)
        partial.replace(path)
        summary[f"Q30_R{mate}"]=summary[f"q30_bases_R{mate}"]/summary[f"bases_R{mate}"]
    summary["chunks"] = chunks
    print("Combined verified legacy spot ranges", len(chunks), summary["pairs"],
          summary["bases_R1"]+summary["bases_R2"], file=log, flush=True)
    return summary


def sra_pair(row, folder, log):
    assert row.archive_url.startswith("https://sra-pub-run-odp.s3.amazonaws.com/")
    archive = folder / f"{row.run_accession}.sra"
    paths = [folder / f"sra_R{mate}.fastq.gz" for mate in (1, 2)]
    marker = folder / "verified_decode.json"
    if marker.is_file():
        checkpoint = json.loads(marker.read_text())
        assert checkpoint["archive_md5"] == row.archive_md5
        for path in paths:
            assert sha256_file(path) == checkpoint["hashes"][path.name]
        full = checkpoint["full_qc"]
        assert full["pairs"] == row.spots
        assert full["bases_R1"] + full["bases_R2"] == row.bases
        print("reused verified decoded FASTQs", checkpoint, file=log, flush=True)
        return paths, full
    retrieve(archive, row.archive_url, row.archive_size, row.archive_md5, log)
    subprocess.run([*ENV, "vdb-validate", archive], cwd=folder, check=True,
                   stdout=log, stderr=log)
    default_decoder=os.environ.get("PERTURBATION_RNA_DECODE","fasterq")
    assert default_decoder in ("fasterq","legacy_chunks")
    preferred = "legacy_chunks" if (row.run_accession in os.environ.get(
        "PERTURBATION_RNA_LEGACY_SRA", "").split(",") or
        (folder/"legacy_chunks").is_dir()) else default_decoder
    if preferred == "legacy_chunks":
        full=chunked_legacy(archive,paths,folder,row,log)
        decoder=preferred
    else:
        try:
            full=fasterq_spots(archive,paths,folder,row,log,"fasterq")
            decoder="fasterq"
        except RuntimeError as error:
            print("Retrying with checkpointed legacy SRA decoder:", repr(error), file=log, flush=True)
            full=chunked_legacy(archive,paths,folder,row,log)
            decoder="legacy_chunks"
    checkpoint = dict(archive_md5=row.archive_md5, full_qc=full, decoder=decoder,
                      hashes={path.name: sha256_file(path) for path in paths})
    print("validated decode", checkpoint, file=log, flush=True)
    temporary = marker.with_suffix(".partial")
    temporary.write_text(json.dumps(checkpoint, indent=2))
    temporary.replace(marker)
    chunk_dir=folder/"legacy_chunks"
    if chunk_dir.is_dir():
        shutil.rmtree(chunk_dir)
    return paths, full


def first_pairs(paths, log):
    lengths = [set(), set()]
    quality = [[], []]
    with gzip.open(paths[0], "rb") as first, gzip.open(paths[1], "rb") as second:
        for n in range(10000):
            left = [first.readline().rstrip(b"\n\r") for _ in range(4)]
            right = [second.readline().rstrip(b"\n\r") for _ in range(4)]
            for record, mate in [(left, 1), (right, 2)]:
                assert record[0].startswith(b"@") and record[2].startswith(b"+")
                assert len(record[1]) == len(record[3])
                lengths[mate - 1].add(len(record[1]))
                quality[mate - 1].extend(record[3])
            # ENA may name the mates accession.spot or accession.spot/1 and /2.
            assert (left[0].split()[0].removesuffix(b"/1") ==
                    right[0].split()[0].removesuffix(b"/2"))
    out = {"pairs_checked": 10000, "lengths_R1": sorted(lengths[0]),
           "lengths_R2": sorted(lengths[1]),
           "Q30_R1": sum(value >= 63 for value in quality[0])/len(quality[0]),
           "Q30_R2": sum(value >= 63 for value in quality[1])/len(quality[1])}
    print(out, file=log, flush=True)
    return out


def parse_star_log(path):
    values = {}
    for line in path.read_text().splitlines():
        if "|" in line:
            key, value = (item.strip() for item in line.split("|", 1))
            values[key] = value
    return values


def verify_counts(counts, stats, row):
    table = pd.read_table(counts, header=None)
    assert table.shape[1] == 4
    assert table[0].is_unique
    assert list(table[0].iloc[:4]) == ["N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"]
    assert (table[[1, 2, 3]] >= 0).all().all()
    assert int(stats["Number of input reads"]) == int(row.spots)
    # STAR GeneCounts uses a fragment per uniquely mapped paired read.
    assigned = table[[1, 2, 3]].iloc[4:].sum().tolist()
    unique = int(stats["Uniquely mapped reads number"])
    for i, count in enumerate(assigned, 1):
        assert count > 0 and count + int(table[i].iloc[2:4].sum()) == unique
    return dict(zip(["assigned_unstranded", "assigned_R1sense", "assigned_R2sense"], assigned))


def check_disk_reserve(row, folder, body=False):
    """Keep 50 GiB globally available, accounting for already verified scratch products."""
    gib=1024**3
    if body and (folder/"alignment_body_ready.json").is_file():
        # The retained unsorted BAM is already charged to disk use. Reserve
        # another two BAM sizes for the coordinate output and possible sort spill.
        additional=2*(folder/"Aligned.out.bam").stat().st_size+gib
    elif (folder/"verified_decode.json").is_file():
        # The archive and mate FASTQs are already on disk. A FANS run still
        # needs unsorted/coordinate BAM and temporary counting files.
        additional=(3*row.fastq_size if body else 0)+gib
    else:
        additional=row.archive_size+(4 if body else 3)*row.fastq_size+gib
    free=shutil.disk_usage(folder).free
    required=50*gib+additional
    if free<required:
        raise RuntimeError(f"Insufficient shared disk reserve for {row.run_accession}: "
                           f"{free/gib:.1f} GiB available, {required/gib:.1f} GiB projected requirement")


def align_one(row, threads, route):
    accession = row.run_accession
    folder = SCRATCH / accession
    output = DATA / "star" / accession
    output.mkdir(parents=True, exist_ok=True)
    checkpoint = output / "complete.json"
    if checkpoint.is_file():
        stored = json.loads(checkpoint.read_text())
        for filename, digest in stored["sha256"].items():
            with (output / filename).open("rb") as handle:
                assert hashlib.file_digest(handle, "sha256").hexdigest() == digest
        return
    folder.mkdir(parents=True, exist_ok=True)
    check_disk_reserve(row,folder)
    os.environ["TMPDIR"] = str(folder)
    os.environ["XDG_CACHE_HOME"] = str(folder / "cache")
    os.environ["NCBI_SETTINGS"] = str(folder / "ncbi_settings")
    with (LOGS / f"{accession}.log").open("a") as log:
        full_qc = None
        if route == "sra":
            paths, full_qc = sra_pair(row, folder, log)
        else:
            try:
                paths = ena_pair(row, folder, log)
            except (subprocess.CalledProcessError, RuntimeError) as error:
                if route == "ena":
                    raise
                print("ENA route failed", repr(error), file=log, flush=True)
                # A partial ENA file is disposable and reproducible.
                for partial in folder.glob("ena_R*.fastq.gz"):
                    partial.unlink()
                paths, full_qc = sra_pair(row, folder, log)
        source = "ENA" if paths[0].name.startswith("ena") else "normalized SRA"
        sample_qc = first_pairs(paths, log)
        report(accession, source, "download verified; STAR")
        prefix = str(output) + "/"
        # Trio TRAP libraries receive the reported 5-base 5' clip. FANS do not.
        clip = 0 if row.assay == "FANS" else 5
        star_tmp = folder / "STAR_tmp"
        command = [*ENV, "STAR", "--runThreadN", str(threads),
                   "--genomeDir", INDEX, "--genomeLoad", "NoSharedMemory",
                   "--readFilesIn", *paths, "--readFilesCommand", "zcat",
                   "--outFileNamePrefix", prefix, "--outTmpDir", star_tmp,
                   "--clip5pNbases", str(clip), str(clip),
                   "--outSAMtype", "None", "--quantMode", "GeneCounts"]
        command = [str(value) for value in command]
        artifacts = ["Log.out", "Log.final.out", "Log.progress.out", "ReadsPerGene.out.tab", "SJ.out.tab"]
        recover=all((output/name).is_file() for name in artifacts)
        if recover:
            previous=(output/"Log.out").read_text()
            progress=(output/"Log.progress.out").read_text()
            recover=previous.rstrip().endswith("ALL DONE!") and progress.rstrip().endswith("ALL DONE!")
            if recover:
                line=next(line for line in previous.splitlines() if line.startswith("STAR --runThreadN"))
                recover=shlex.split(line)==command[command.index("STAR"):]
        if recover:
            print("Recovering complete STAR gene counts with matching command and finished logs",file=log,flush=True)
        else:
            if star_tmp.is_dir():
                shutil.rmtree(star_tmp)
            print(" ".join(command), file=log, flush=True)
            subprocess.run(command, cwd=folder, stdout=log, stderr=log, check=True)
    stats = parse_star_log(output / "Log.final.out")
    assigned = verify_counts(output / "ReadsPerGene.out.tab", stats, row)
    artifacts = ["Log.out", "Log.final.out", "Log.progress.out", "ReadsPerGene.out.tab", "SJ.out.tab"]
    hashes = {}
    for filename in artifacts:
        with (output / filename).open("rb") as handle:
            hashes[filename] = hashlib.file_digest(handle, "sha256").hexdigest()
    state = dict(accession=accession, route=source, sample_qc=sample_qc, full_qc=full_qc,
                 star_stats=stats, **assigned, sha256=hashes)
    temporary = checkpoint.with_suffix(".partial")
    temporary.write_text(json.dumps(state, indent=2))
    temporary.replace(checkpoint)
    # Completed outputs and logs are retained. Verified raw copies can be regenerated.
    shutil.rmtree(folder)
    report(accession, "complete", assigned, stats["Uniquely mapped reads %"])


def order(row):
    if row.assay == "FANS":
        if row.condition == "ctrl" and row.rep <= 6:
            tier = 0
        elif row.condition == "etv1":
            tier = 0
        elif row.condition in ("ctrl", "top1_2b"):
            tier = 1
        else:
            tier = 2
    else:
        tier = {"TRAP_KD": 3, "TRAP_CD1": 4, "TRAP_background": 5}[row.assay]
    # Interleave similarly labeled controls and knockdowns. Their group identities
    # and matching control sets will be validated against expression fingerprints.
    return tier, row.rep, row.condition


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--route", choices=["auto", "ena", "sra"], default="auto")
    parser.add_argument("--accession")
    parser.add_argument("--max-new", type=int, default=None)
    parser.add_argument("--assay", choices=["FANS", "TRAP_KD", "TRAP_CD1", "TRAP_background"])
    args = parser.parse_args()
    for dir in (SCRATCH, LOGS, DATA):
        dir.mkdir(parents=True, exist_ok=True)
    os.environ["TMPDIR"] = str(SCRATCH)
    os.environ["XDG_CACHE_HOME"] = str(SCRATCH / "cache")
    os.environ["NCBI_SETTINGS"] = str(SCRATCH / "ncbi_settings")
    manifest = pd.read_table(DATA / "sample_manifest.tsv")
    extra = DATA / "sample_manifest_background.tsv"
    if extra.is_file():
        manifest = pd.concat([manifest, pd.read_table(extra)], ignore_index=True)
    assert manifest.run_accession.is_unique
    rows = manifest.itertuples(index=False)
    completed_new = 0
    for row in sorted(rows, key=order):
        if args.accession is not None and row.run_accession != args.accession:
            continue
        if args.assay is not None and row.assay != args.assay:
            continue
        if (DATA / "star" / row.run_accession / "complete.json").is_file():
            continue
        align_one(row, args.threads, args.route)
        completed_new += 1
        if args.max_new is not None and completed_new >= args.max_new:
            break


if __name__ == "__main__":
    main()
