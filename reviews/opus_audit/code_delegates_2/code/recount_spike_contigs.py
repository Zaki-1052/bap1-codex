# research/reviews/opus_audit/code_delegates_2/code/recount_spike_contigs.py
"""Independent recount of non-mouse species pairs (including P1 cre) and pUC19 237/309 junction reads.

From the spike delegate's BAMs (read-only): concordant pairs per contig in <lib>.nonmouse.bam, with the primary
filter (min mate MAPQ >= 30, margin = AS_nonmouse_pair - AS_mouse_pair >= 12, mouse score from <lib>.cand_mm10.bam,
unaligned mate = -0.6 - 0.6 L - 1); species = contig with yeast_*/fly_* collapsed, as in make_combined.py.
Local-mode mates in <lib>.vectors.bam on pUC19 starting at 237 with a >= 10 nt left soft clip or ending at 309 with
a >= 10 nt right soft clip. Compares with spike/results/expansion/species_counts_primary.tsv and puc19_junction_reads.tsv.
"""
from pathlib import Path

import pandas as pd
import pysam

S = Path("/data2/codex/work/scratch/opus/spike")
SP = Path("/data2/codex/research/investigations/ub_composition/spike")
OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2/results")


def species(c):
    return "yeast" if c.startswith("yeast_") else "fly" if c.startswith("fly_") else "ecoli" if c == "ecoli_MG1655" else c


def main():
    libs = pd.read_csv(SP / "expansion_libraries.tsv", sep="\t", dtype=str).library.tolist()
    rows, jrows = [], []
    for lib in libs:
        mates = {}
        with pysam.AlignmentFile(str(S / f"bam/{lib}.nonmouse.bam"), "rb", check_sq=False) as f:
            for r in f:
                if r.flag & 0x904:
                    continue
                mates.setdefault(r.query_name, []).append((r.reference_name, r.mapping_quality, r.get_tag("AS")))
        mouse = {}
        with pysam.AlignmentFile(str(S / f"bam/{lib}.cand_mm10.bam"), "rb", check_sq=False) as f:
            for r in f:
                if r.flag & 0x900:
                    continue
                v = (-0.6 - 0.6 * len(r.query_sequence)) - 1 if r.is_unmapped else r.get_tag("AS")
                mouse[r.query_name] = mouse.get(r.query_name, 0.0) + v
        cnt = {}
        for q, m in mates.items():
            assert len(m) == 2 and m[0][0] == m[1][0], (lib, q, m)
            if min(m[0][1], m[1][1]) >= 30 and (m[0][2] + m[1][2]) - mouse[q] >= 12:
                sp = species(m[0][0])
                cnt[sp] = cnt.get(sp, 0) + 1
        for sp, n in cnt.items():
            rows.append(dict(library=lib, species=sp, pairs_recount=n))
        j = dict(library=lib, left_237_clip10=0, right_309_clip10=0)
        with pysam.AlignmentFile(str(S / f"bam/{lib}.vectors.bam"), "rb", check_sq=False) as f:
            for r in f:
                if r.flag & 0x904 or r.reference_name != "pUC19":
                    continue
                cig = r.cigartuples
                lc = cig[0][1] if cig[0][0] == 4 else 0
                rc = cig[-1][1] if cig[-1][0] == 4 else 0
                j["left_237_clip10"] += int(r.reference_start == 237 and lc >= 10)
                j["right_309_clip10"] += int(r.reference_end == 309 and rc >= 10)
        jrows.append(j)
        print(lib, cnt.get("P1_cre", 0), cnt.get("ecoli", 0), j, flush=True)
    D = pd.DataFrame(rows)
    orig = pd.read_csv(SP / "results/expansion/species_counts_primary.tsv", sep="\t")[["library", "species", "pairs"]]
    M = D.merge(orig, on=["library", "species"], how="outer").fillna(0)
    M["diff"] = M.pairs_recount - M.pairs
    M.to_csv(OUT / "spike_recount_species.tsv", sep="\t", index=False)
    J = pd.DataFrame(jrows).merge(pd.read_csv(SP / "results/expansion/puc19_junction_reads.tsv", sep="\t"),
                                  on="library", suffixes=("_recount", "_orig"))
    J.to_csv(OUT / "spike_recount_junctions.tsv", sep="\t", index=False)
    print("species rows:", len(M), "rows differing:", int((M["diff"] != 0).sum()))
    print(M[M.species == "P1_cre"].sort_values("library").to_string(index=False))
    print(J.to_string(index=False))


if __name__ == "__main__":
    main()
