# reviews/strand_biology/tet_panel.py
"""Recover the Ravichandran et al. Fig 6a cellular slopes, orient pairs and compare Fig 6c."""
import argparse
import csv
import hashlib
import itertools
import math
import statistics
from pathlib import Path

PRIMARY_SHA = "ee8a0c6f5956944e73e8c67f699e27db9f402006b6f96c9cb855e36117e2bca3"
# Read directly from published Fig. 6A (pp/hour). Positions 17-246 are not annotated.
TOP = [
    ("CACGTC", -1.83), ("GACGTC", -1.80), ("CACGTG", -1.76), ("GACGTG", -1.75),
    ("CACGAG", -1.75), ("TACGTC", -1.74), ("GACGAG", -1.73), ("GACGAT", -1.71),
    ("TACGTG", -1.67), ("CACGGT", -1.66), ("GACGGT", -1.65), ("CACGTA", -1.63),
    ("GACGTA", -1.61), ("CCCGTC", -1.60), ("GCCGTG", -1.59), ("CACGAC", -1.59)]
BOTTOM = [
    ("TGCGCA", -0.23), ("ATCGCC", -0.22), ("TTCGCA", -0.21), ("TTCGCC", -0.21),
    ("TTCGCT", -0.21), ("AGCGCA", -0.20), ("GGCGCC", -0.18), ("GGCGCG", -0.17),
    ("CGCGCG", -0.02), ("ATCGCG", -0.01)]


def reverse(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def mcgw(seq):
    assert len(seq) == 6 and seq[2:4] == "CG"
    return int(seq[1] in "AC" and seq[4] in "AT")


def slopes(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != PRIMARY_SHA:
        raise ValueError("Not the reviewed input file")
    with path.open() as f:
        reader = csv.reader(f, delimiter="\t")
        fields = next(reader)
        assert fields[0] == "Motif"
        rates = {}
        for name, motif, *values in reader:
            # File has R row names without an explicit header.
            assert name == motif and name not in rates
            rates[motif] = dict(zip(fields[1:], map(float, values), strict=True))
    expected = {a + b + "CG" + c + d for a, b, c, d in itertools.product("ACGT", repeat=4)}
    assert set(rates) == expected
    assert all(math.isfinite(x) for row in rates.values() for x in row.values())
    return rates


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    rates = slopes(args.raw)
    # Identify the published column empirically. Dataverse field labels include both 72 and 84.
    for col in rates["AACGAA"]:
        order = sorted((vals[col], seq) for seq, vals in rates.items())
        endpoints = [(seq, round(rate, 2)) for rate, seq in order[:16] + order[-10:]]
        matches = sum(x == y for x, y in zip(endpoints, TOP + BOTTOM, strict=True))
        assert (matches == 26) == (col == "non_CGI_84")
        print(col, "matching rank, sequence and signed slope at endpoints", matches, "/26")
    signal = {s: -v["non_CGI_84"] for s, v in rates.items()}
    assert min(signal.values()) > 0
    single = [s for s in rates if mcgw(s) and not mcgw(reverse(s))]
    assert len(single) == 48 and {s[1:5] for s in single} == {"ACGA", "CCGA", "CCGT"}
    assert sum(mcgw(s) and mcgw(reverse(s)) for s in rates) == 16
    for col in ("non_CGI_84", "non_CGI_72", "non_CGI_Dec"):
        excess = [rates[reverse(s)][col]-rates[s][col] for s in single]
        print(col, "MCGW preference in", sum(v > 0 for v in excess), "/", len(single),
              "complement pairs. Mean, min, max", statistics.mean(excess), min(excess), max(excess))
        for quartet in ("ACGA", "CCGA", "CCGT"):
            vals = [v for v, s in zip(excess, single) if s[1:5] == quartet]
            print(col, quartet, sum(v > 0 for v in vals), "/", len(vals), "mean", statistics.mean(vals))
    # Positive loss speed denotes faster loss of bisulfite protection in cells.
    with args.out.open("x") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["hexamer", "rc", "mcgw", "mcgw_minus_rc", "loss_pp_per_h",
                         "loss_minus_rc_pp_per_h", "loss_rank", "source_non_CGI_84",
                         "source_non_CGI_72", "source_non_CGI_Dec"])
        rank = {s: i for i, s in enumerate(sorted(signal, key=signal.get, reverse=True), start=1)}
        for s in sorted(rates):
            rc = reverse(s)
            assert reverse(rc) == s
            writer.writerow([s, rc, mcgw(s), mcgw(s) - mcgw(rc), signal[s], signal[s] - signal[rc],
                             rank[s], rates[s]["non_CGI_84"], rates[s]["non_CGI_72"],
                             rates[s]["non_CGI_Dec"]])
    print(args.out.name, hashlib.sha256(args.out.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
