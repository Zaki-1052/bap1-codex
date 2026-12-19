# reviews/strand_biology/tet_counts.py
"""Strand-aware Bismark call counts for short motifs in the Ravichandran mTET3-CD reference."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import re
import resource
import subprocess
import sys
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import pysam
from tet_panel import reverse

HEX = np.array([a + b + "CG" + c + d for a, b, c, d in itertools.product("ACGT", repeat=4)])
RC = np.array([np.searchsorted(HEX, reverse(word)) for word in HEX])
assert np.all(RC[RC] == np.arange(len(HEX)))


def check_input(path, sha):
    if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
        raise ValueError(f"Wrong file {path}")


def supplementary_counts(store):
    # Table S1 contains protected and total CG counts, independent of genomic stratification.
    path = store / "s1_s2.zip"
    if not path.exists():
        url = "https://pmc-oa-opendata.s3.amazonaws.com/PMC9451156.1/sciadv.abm2427_data_files_s1_and_s2.zip"
        path.write_bytes(subprocess.run(["curl", "-fsSL", "--max-time", "25", "--max-filesize", "40000",
                                         url], stdout=subprocess.PIPE, check=True).stdout)
    check_input(path, "4dab9fe02209e7d3472baac5aea12cb96915c4a8517474f8942c1cfa6f5b33a4")
    with zipfile.ZipFile(path) as z:
        w = openpyxl.load_workbook(io.BytesIO(z.read("sciadv.abm2427_data_file_s1.xlsx")),
                                  read_only=True, data_only=True)
        return {row[0]: row[8:11] for row in w["Sheet1"].values if str(row[0]).startswith("ESC_TET_TKO_TET3")}


def aliases(contigs):
    result = {}
    for key in contigs:
        match = re.fullmatch(r"chr(?:[0-9XY]+|Un)_((?:GL|JH)[0-9]+)(?:_random)?", key)
        alias = match.group(1) + ".1" if match else ("MT" if key == "chrM" else key.removeprefix("chr"))
        assert alias not in result
        result[alias] = key
    return result


def bed_index(path):
    frame = pd.read_csv(path, sep="\t", names=["chrom", "start", "end"], dtype={"chrom": str})
    assert (frame.end > frame.start).all()
    # Some intervals overlap, and the file isn't fully sorted. A base is covered if more
    # intervals started by then than had ended by then, for half-open BED coordinates.
    return {chrom: (np.sort(d.start), np.sort(d.end)) for chrom, d in frame.groupby("chrom")}


def overlap(islands, chrom, first, last):
    if chrom not in islands:
        return np.zeros(len(first), dtype=bool)
    starts, ends = islands[chrom]
    return starts.searchsorted(last, side="right") > ends.searchsorted(first, side="right")


def count_chrom(d, seq, chrom, islands, scope):
    pos = d[3].to_numpy(dtype=np.int64) - 1  # 1-based Bismark coordinate, including G on the other strand
    assert pos.min() >= 0 and pos.max() < len(seq)
    rev = (seq[pos] == ord("G"))
    anchor = pos - rev
    interior = (anchor>=2) & (anchor+3<len(seq))
    safe = np.clip(anchor, 2, len(seq)-4)
    # As in the source hexamer analysis, retain only reference-verified CGs.
    # Do not impute a displaced CG when the deposited position has no CG.
    cg = interior & (seq[safe] == ord("C")) & (seq[safe+1] == ord("G"))
    code = np.zeros(256, np.int16) + 4
    code[[ord(b) for b in "ACGT"]] = range(4)
    word = np.zeros(len(pos), np.int16)
    valid = cg.copy()
    for offset in (-2, -1, 2, 3):
        val = code[seq[safe + offset]]
        valid &= val != 4
        word = word * 4 + val
    word[~valid] = 0
    word[rev] = RC[word[rev]]
    # Check independent string slicing using the published orientation convention.
    for i in np.linspace(0, len(pos)-1, min(50, len(pos)), dtype=int):
        p = pos[i]
        if not interior[i]:
            assert not valid[i]
            continue
        if seq[p] == ord("C"):
            ref = seq[p-2:p+4].tobytes().decode()
        elif seq[p] == ord("G"):
            ref = reverse(seq[p-3:p+3].tobytes().decode())
        else:
            assert not valid[i]
            continue
        assert valid[i] == bool(re.fullmatch("[ACGT]{2}CG[ACGT]{2}", ref))
        if valid[i]:
            assert HEX[word[i]] == ref
    # The authors' posted CGI script makes Bismark's coordinate a zero-width BED interval.
    # Compare the exact base, this interval expanded by one bp on each side and both dyad bases.
    masks = {
        "all": valid,
        "base_nonCGI": valid & ~overlap(islands, chrom, pos, pos),
        "expanded_nonCGI": valid & ~overlap(islands, chrom, pos, pos+1),
        "dyad_nonCGI": valid & ~overlap(islands, chrom, anchor, anchor+1),
    }
    protected = (d[4].to_numpy() == "Z")
    for mask, selected in masks.items():
        for strand, subset in (("+", ~rev), ("-", rev)):
            keep = selected & subset
            scope[mask, strand][0] += np.bincount(word[keep], minlength=256)
            scope[mask, strand][1] += np.bincount(word[keep & protected], minlength=256)
    return dict(rows=len(pos), boundary=int((~interior).sum()),
                non_cg=int((interior & ~cg).sum()), bad_flank=int((cg & ~valid).sum()),
                valid=int(valid.sum()), reverse_valid=int((valid & rev).sum()),
                non_cg_reverse=int((interior & ~cg & rev).sum()),
                non_cg_protected=int((interior & ~cg & protected).sum()))


def run(args):
    args.out.mkdir(parents=True, exist_ok=False)
    manifest = list(csv.DictReader(args.manifest.open(), delimiter="\t"))
    for r in manifest:
        check_input(args.store / r["name"], r["sha256"])
    totals = supplementary_counts(args.store)
    islands = bed_index(args.store / "CpG_Il_mm10.bed")
    assert Path(str(args.ref) + ".fai").exists()
    print(args.ref, hashlib.file_digest(args.ref.open("rb"), "sha256").hexdigest())
    with pysam.FastaFile(str(args.ref)) as f:
        genome = {k:np.frombuffer(f.fetch(v).encode("ascii"), np.uint8) for k,v in aliases(f.references).items()}
    assert set(islands).issubset(genome)
    print("Contigs", len(genome), "CGI contigs", len(islands))
    all_counts = []
    summary = []
    qc = []
    for sample in manifest:
        if sample["assay"] == "reference":
            continue
        gsm = sample["gsm"]
        file = args.store / sample["name"]
        with gzip.open(file, "rt") as f:
            assert next(f).strip() == "Bismark methylation extractor version v0.22.3"
        calls = pd.read_csv(file, sep="\t", skiprows=1, header=None, usecols=[1, 2, 3, 4],
                            dtype={1:str, 2:str, 3:np.int64, 4:str})
        assert set(calls[4]) == {"Z","z"} and set(calls[1]) == {"+","-"}
        assert ((calls[4] == "Z") == (calls[1] == "+")).all()  # column 2 is NOT genomic strand
        raw = int((calls[4] == "Z").sum())
        title = sample["name"].removeprefix(gsm + "_").removesuffix(".txt.gz")
        expected = totals[title]
        assert (raw, len(calls)-raw, len(calls)) == expected, (gsm, raw, len(calls), expected)
        counts = {(mask,s):np.zeros((2,256), dtype=np.int64)
                  for mask in ("all","base_nonCGI","expanded_nonCGI","dyad_nonCGI") for s in "+-"}
        for chrom, d in calls.groupby(2):
            qc.append(dict(gsm=gsm,chrom=chrom,**count_chrom(d, genome[chrom], chrom, islands, counts)))
        if sum(counts["all", strand][0].sum() for strand in "+-") < 0.95*len(calls):
            raise ValueError(f"Reference concordance below 95% for {gsm}")
        meta = {k:sample[k] for k in ("assay", "hour", "rep", "gsm")}
        summary.append({**meta, "protected":raw, "calls":len(calls), "matches_S1":True})
        for (mask,s), (den,num) in counts.items():
            all_counts.append(pd.DataFrame({**meta, "scope":mask, "strand":s,
                                            "hexamer":HEX, "protected":num, "calls":den}))
        print(gsm, raw, len(calls), "verified", expected)
    assert len(all_counts) == 96
    for name, frame in [("counts", pd.concat(all_counts)), ("qc", pd.DataFrame(qc)), ("totals", pd.DataFrame(summary))]:
        frame.to_csv(args.out / (name + ".tsv"), sep="\t", index=False)
    print("Peak process RSS (KiB)", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("store","manifest","ref","out"):
        p.add_argument(name, type=Path)
    print(datetime.now(timezone.utc), sys.version, pd.__version__, np.__version__, pysam.__version__, openpyxl.__version__)
    run(p.parse_args())
    print(datetime.now(timezone.utc), "completed")
