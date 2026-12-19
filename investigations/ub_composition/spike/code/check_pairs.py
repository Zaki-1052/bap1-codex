# check_pairs.py: confirm that R1 and R2 FASTQs have the same number of records and matching read names.
# Names are compared after removing anything after the first whitespace and a trailing /1 or /2.
import sys
def names(path):
    with open(path) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 0:
                assert line.startswith("@"), (path, i)
                n = line[1:].split()[0]
                if n.endswith("/1") or n.endswith("/2"): n = n[:-2]
                yield n
lib, r1, r2 = sys.argv[1:4]
n = mism = 0
first = None
for a, b in zip(names(r1), names(r2)):
    n += 1
    if first is None: first = a
    if a != b: mism += 1
n1 = sum(1 for _ in open(r1)) // 4
n2 = sum(1 for _ in open(r2)) // 4
print(f"{lib}\t{n1}\t{n2}\t{n}\t{mism}\t{first}")
sys.exit(1 if (mism or n1 != n2) else 0)
