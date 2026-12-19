# make_combined.py: build the combined non-mouse FASTA with species-prefixed contig names.
import gzip, sys, os
refs = sys.argv[1]; out = sys.argv[2]
single = {  # accession file -> contig name
 "NC_000913.3.fa": "ecoli_MG1655", "NC_001416.1.fa": "lambda", "L09137.2.fa": "pUC19",
 "X03453.1.fa": "P1_cre", "NC_001422.1.fa": "phiX174", "J01749.1.fa": "pBR322",
 "V00618.1.fa": "Tn5_neo", "J02400.1.fa": "SV40"}
fly_keep = {"chr2L","chr2R","chr3L","chr3R","chr4","chrX","chrY","chrM"}
def read_fa(path):
    op = gzip.open if path.endswith(".gz") else open
    name, seq = None, []
    with op(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name: yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else: seq.append(line.upper())
    if name: yield name, "".join(seq)
with open(out, "w") as fo:
    def w(n, s):
        assert len(s) > 0
        fo.write(f">{n}\n")
        for i in range(0, len(s), 80): fo.write(s[i:i+80] + "\n")
    for f, n in single.items():
        recs = list(read_fa(os.path.join(refs, f))); assert len(recs) == 1, f
        w(n, recs[0][1])
    for n, s in read_fa(os.path.join(refs, "sacCer3.fa.gz")): w("yeast_" + n, s)
    for n, s in read_fa(os.path.join(refs, "dm6.fa.gz")):
        if n in fly_keep: w("fly_" + n, s)
