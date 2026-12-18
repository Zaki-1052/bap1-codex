#!/usr/bin/env python
# research/investigations/rna/quantify_public_rna.py
"""Quantify the deposited early and adult RNA libraries with one Salmon workflow.

Adult reads are already staged as untrimmed SRA FASTQs in the lab directory.
For early samples, download original submitted paired FASTQs using NCBI's
public archive URLs, verifying MD5. For the two accessions without original
files exposed, download the normalized SRA object, validate the archive,
convert to paired compressed FASTQs and verify spot identities. Remove only
verified disposable copies after success.
The archive's accession identifies each library; original mouse IDs are not
assigned by order.
"""
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path


def load_manifest(args):
    with args.metadata.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    local_ids = {}
    with (args.rna_data / "fastqs/sra_ids_bap1math1_rnaseq.txt").open() as handle:
        for line in handle:
            accession, sample = line.split()
            local_ids[accession] = sample

    with args.original_metadata.open() as handle:
        original = {row["accession"]: row for row in csv.DictReader(handle, delimiter="\t")}
    result = []
    for row in rows:
        title = row["experiment_title"]
        stage = "adult" if "RNAseq_late_" in title else "p12"
        group = "mut" if "mutant" in title else "ctrl"
        assert f"RNAseq_{'late' if stage == 'adult' else 'early'}_" in title
        assert group == "mut" or "control" in title
        accession = row["run_accession"]
        submitted = original[accession]
        assert int(submitted["read_count"]) == int(row["read_count"])
        route = "local_sra_fastq" if stage == "adult" else (
            "public_original_fastq" if submitted["url1"] and submitted["url2"] else "public_sra_archive")
        result.append({
            "accession": accession,
            "biosample": row["sample_accession"],
            "stage": stage,
            "group": group,
            "local_sample": local_ids.get(row["run_accession"], ""),
            "fastq_ftp": row["fastq_ftp"],
            "fastq_bytes": row["fastq_bytes"],
            "fastq_md5": row["fastq_md5"],
            "read_count": row["read_count"],
            "base_count": row["base_count"],
            "route": route,
            **{key: value for key, value in submitted.items()
               if key not in ("accession", "read_count")},
        })
    assert len(result) == 24
    assert len({r["accession"] for r in result}) == 24
    for stage, expected in (("adult", 7), ("p12", 5)):
        for condition in ("mut", "ctrl"):
            assert sum(r["stage"] == stage and r["group"] == condition for r in result) == expected
    assert len(local_ids) == 14
    assert all(r["local_sample"].startswith("RNAseqLate" + r["group"].capitalize())
               for r in result if r["stage"] == "adult")
    order = {"public_original_fastq": 0, "public_sra_archive": 1, "local_sra_fastq": 2}
    return sorted(result, key=lambda r: (order[r["route"]], r["accession"]))


def report(message):
    print(datetime.now(timezone.utc).isoformat(), message, flush=True)


def split_spots_to_fastq(archive, paths, directory, env_prefix, expected_pairs, log):
    """Use fastq-dump's streaming mode and verify read identities before pairing.

    Its built-in gzip path was slow. Pigz level 1 provides lossless
    compression using one process per mate. No uncompressed FASTQ is stored.
    """
    for path in paths:
        if path.exists():
            path.unlink()
    command = env_prefix + ["fastq-dump", "--split-spot", "--skip-technical",
                            "--stdout", "--readids", str(archive)]
    log.write(" ".join(command) + "\n")
    log.flush()
    dump = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log,
                            cwd=directory, bufsize=1024 * 1024)
    compressors = []
    outputs = []
    pairs = 0
    try:
        for path in paths:
            output = path.open("wb")
            outputs.append(output)
            compressor = subprocess.Popen(env_prefix + ["pigz", "-1", "-p", "1", "-c"],
                                           stdin=subprocess.PIPE, stdout=output, stderr=log,
                                           cwd=directory, bufsize=1024 * 1024)
            compressors.append(compressor)
        while True:
            first = dump.stdout.readline()
            if not first:
                break
            records = []
            mate_header = first
            for mate in (1, 2):
                seq, plus, qual = (dump.stdout.readline() for _ in range(3))
                if not qual or plus[:1] != b"+" or len(seq) != len(qual):
                    raise RuntimeError(f"Invalid FASTQ record at pair {pairs + 1}")
                token = mate_header.split(None, 1)[0]
                spot, read = token.rsplit(b".", 1)
                if read != str(mate).encode() or not spot.startswith(b"@"):
                    raise RuntimeError(f"Unexpected mate identity: {token!r}")
                if mate == 1:
                    first_spot = spot
                    mate_header = dump.stdout.readline()
                elif spot != first_spot:
                    raise RuntimeError(f"Unpaired spot identities: {first_spot!r} and {spot!r}")
                records.append(spot + b"\n" + seq + b"+\n" + qual)
            for compressor, record in zip(compressors, records):
                compressor.stdin.write(record)
            pairs += 1
        dump.stdout.close()
        statuses = [dump.wait()]
        for compressor in compressors:
            compressor.stdin.close()
            statuses.append(compressor.wait())
        if any(statuses) or pairs != expected_pairs:
            raise RuntimeError(f"Archive conversion: statuses {statuses}, {pairs} / {expected_pairs} pairs")
        log.write(f"Converted {pairs} validated complete pairs\n")
    finally:
        for process in [dump] + compressors:
            if process.poll() is None:
                process.terminate()
                process.wait()
        for output in outputs:
            output.close()


def retrieve_original_mates(row, directory, log_path):
    paths = [directory / f"{row['accession']}.{mate}.original.fastq.gz" for mate in (1, 2)]
    sizes = [int(row[f"size{mate}"]) for mate in (1, 2)]
    assert shutil.disk_usage(directory).free > sum(sizes) + 2**30
    with log_path.open("a") as log:
        processes = []
        for mate, path, size in zip((1, 2), paths, sizes):
            if path.exists() and path.stat().st_size == size:
                with path.open("rb") as f:
                    valid = hashlib.file_digest(f, "md5").hexdigest() == row[f"md5_{mate}"]
                if valid:
                    continue
                path.unlink()
            if path.exists() and path.stat().st_size > size:
                raise RuntimeError(f"Old FASTQ file exceeds expected size: {path}")
            command = ["curl", "--fail", "--silent", "--show-error", "--location",
                       "--retry", "4", "--retry-connrefused", "--continue-at", "-",
                       "--connect-timeout", "30", "--max-time", "3600",
                       "--output", str(path), row[f"url{mate}"]]
            log.write(" ".join(command) + "\n")
            log.flush()
            processes.append(subprocess.Popen(command, stdout=log, stderr=log))
        statuses = [process.wait() for process in processes]
        if any(statuses):
            raise RuntimeError(f"Original FASTQ download failed with statuses {statuses}")
        for mate, path, size in zip((1, 2), paths, sizes):
            observed_size = path.stat().st_size
            with path.open("rb") as f:
                digest = hashlib.file_digest(f, "md5").hexdigest()
            log.write(f"{path.name}: size={observed_size}, md5={digest}\n")
            if observed_size != size or digest != row[f"md5_{mate}"]:
                raise RuntimeError(f"Original FASTQ verification failed: {path}")
    return paths


def download_pair(row, directory, log_path, conda):
    accession = row["accession"]
    archive = directory / f"{accession}.sra"
    url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{accession}/{accession}"
    paths = [directory / f"{accession}_{mate}.fastq.gz" for mate in (1, 2)]
    converted = directory / f"{accession}.converted"
    env_prefix = [str(conda), "run", "--no-capture-output", "-n", "te_analysis"]
    with log_path.open("a") as log:
        # The public object is a normalized SRA archive. ENA FASTQ hashes
        # are not hashes of these SRA-derived files.
        if not converted.exists():
            headers = subprocess.check_output(
                ["curl", "--fail", "--silent", "--show-error", "--head", "--location",
                 "--retry", "3", "--retry-connrefused", "--max-time", "60", url], text=True)
            lengths = [int(line.split(":", 1)[1]) for line in headers.splitlines()
                       if line.lower().startswith("content-length:")]
            if len(lengths) != 1:
                raise RuntimeError(f"Unexpected S3 object response for {accession}: {headers}")
            expected_size = lengths[0]
            expected_fastq_size = sum(int(size) for size in row["fastq_bytes"].split(";"))
            assert shutil.disk_usage(directory).free > expected_size + 1.4 * expected_fastq_size
            if archive.exists() and archive.stat().st_size > expected_size:
                raise RuntimeError(f"Archive exceeds expected size: {archive}")
            before = archive.stat().st_size if archive.exists() else 0
            if before < expected_size:
                command = ["curl", "--fail", "--silent", "--show-error", "--location",
                           "--retry", "4", "--retry-connrefused", "--continue-at", "-",
                           "--connect-timeout", "30", "--max-time", "3600",
                           "--output", str(archive), url]
                log.write(" ".join(command) + "\n")
                log.flush()
                subprocess.run(command, check=True, stdout=log, stderr=log)
            if archive.stat().st_size != expected_size:
                raise RuntimeError(f"Unexpected SRA object size for {archive}")
            report(f"{accession}: archive downloaded; checking internal checksums")
            command = env_prefix + ["vdb-validate", str(archive)]
            log.write(" ".join(command) + "\n")
            log.flush()
            subprocess.run(command, check=True, stdout=log, stderr=log, cwd=directory)
            split_spots_to_fastq(archive, paths, directory, env_prefix,
                                int(row["read_count"]), log)
            if not all(path.is_file() and path.stat().st_size > 0 for path in paths):
                raise RuntimeError(f"FASTQ conversion did not produce two mates for {accession}")
            converted.write_text("validated SRA object, compressed paired FASTQ conversion complete\n")
            archive.unlink()
        if not all(path.is_file() and path.stat().st_size > 0 for path in paths):
            raise RuntimeError(f"FASTQ conversion marker but missing mate for {accession}")
    return paths, converted


def validate_quant(directory, expected_count):
    quant = directory / "quant.sf"
    metadata = directory / "aux_info/meta_info.json"
    if not quant.is_file() or not metadata.is_file():
        return False
    with metadata.open() as handle:
        observed = json.load(handle)
    # ENA read_count reports the number of spots (pairs for these paired libraries).
    if observed["num_processed"] != expected_count:
        raise RuntimeError(f"{directory}: processed {observed['num_processed']} expected {expected_count}")
    if not 0 < observed["percent_mapped"] <= 100:
        raise RuntimeError(f"{directory}: invalid mapping rate")
    with quant.open() as handle:
        assert handle.readline().rstrip("\n") == "Name\tLength\tEffectiveLength\tTPM\tNumReads"
        assert sum(1 for _ in handle) > 100000
    return True


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--original-metadata", type=Path, required=True)
    parser.add_argument("--rna-data", type=Path, required=True)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--retained", type=Path, required=True)
    parser.add_argument("--logs", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--conda", type=Path, default=Path("/home/ubuntu/miniconda3/bin/conda"))
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--manifest-only", action="store_true", help="Write and validate accession/source manifest without downloads or quantification.")
    parser.add_argument("--accessions", nargs="+", help="Quantify only these named public accessions; keep independent jobs disjoint.")
    args = parser.parse_args()
    for directory in (args.scratch, args.retained, args.logs):
        directory.mkdir(parents=True, exist_ok=True)
    rows = load_manifest(args)
    with args.manifest.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    if args.manifest_only:
        report("Public RNA sample manifest written and validated")
        return
    if args.accessions:
        requested = set(args.accessions)
        if len(requested) != len(args.accessions) or not requested.issubset({row["accession"] for row in rows}):
            raise RuntimeError("Requested accessions must be distinct members of the full manifest")
        rows = [row for row in rows if row["accession"] in requested]

    for row in rows:
        accession = row["accession"]
        output = args.retained / accession
        log_path = args.logs / f"{accession}_salmon.log"
        count = int(row["read_count"])
        if validate_quant(output, count):
            report(f"{accession}: validated previous Salmon result")
            continue
        if output.exists():
            raise RuntimeError(f"Incomplete Salmon output {output}; inspect before retry")
        report(f"{accession}: starting {row['stage']} {row['group']}")
        if row["route"] == "public_original_fastq":
            paths = retrieve_original_mates(row, args.scratch, log_path)
            converted = None
        elif row["route"] == "public_sra_archive":
            paths, converted = download_pair(row, args.scratch, log_path, args.conda)
        else:
            paths = [args.rna_data / "fastqs" / f"{row['local_sample']}_{mate}.fastq.gz"
                     for mate in (1, 2)]
            assert all(path.is_file() for path in paths)
        command = [str(args.conda), "run", "--no-capture-output", "-n", "salmon",
                   "salmon", "quant", "--index", str(args.rna_data / "vM10_index"),
                   "--libType", "A", "--mates1", str(paths[0]), "--mates2", str(paths[1]),
                   "--threads", str(args.threads), "--validateMappings",
                   "--seqBias", "--gcBias", "--output", str(output)]
        with log_path.open("a") as log:
            log.write(" ".join(command) + "\n")
            log.flush()
            subprocess.run(command, check=True, stdout=log, stderr=log)
        if not validate_quant(output, count):
            raise RuntimeError(f"Salmon output missing: {accession}")
        if row["stage"] == "p12":
            for path in paths:
                path.unlink()
            if converted is not None:
                converted.unlink()
        report(f"{accession}: complete")
    report("All libraries quantified")


if __name__ == "__main__":
    main()
