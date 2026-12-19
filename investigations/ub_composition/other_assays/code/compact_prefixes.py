# research/investigations/ub_composition/other_assays/code/compact_prefixes.py
"""Repair a count table written by the first counts.py version.

That version summarized read-name prefixes by splitting at '.', which for Illumina-style names
(the RING1B lab BAMs) kept each whole read name, producing a ~6 GB qname_prefixes column.
All count columns are unaffected. This script streams the table, collapses the prefix dictionary
to the instrument field before the first ':' (SRR accessions are kept as is) and writes a compact table.
"""
import json
import sys
from collections import Counter


def collapse(d):
    c = Counter()
    for k, v in d.items():
        c[k if k.startswith("SRR") else k.split(":", 1)[0]] += v
    return dict(c)


def main(src, dst):
    with open(src) as fi, open(dst, "w") as fo:
        header = fi.readline().rstrip("\n").split("\t")
        j = header.index("qname_prefixes")
        fo.write("\t".join(header) + "\n")
        for line in fi:
            f = line.rstrip("\n").split("\t")
            raw = f[j]
            if raw.startswith('"'):
                raw = raw[1:-1].replace('""', '"')
            f[j] = json.dumps(collapse(json.loads(raw)))
            fo.write("\t".join(f) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
