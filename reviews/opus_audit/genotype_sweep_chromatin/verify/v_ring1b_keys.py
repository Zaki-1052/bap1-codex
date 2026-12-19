# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_ring1b_keys.py
"""RING1B Bap1 counts with the verifier's name-paired fragments under two duplicate keys:
  ns = (start, end)            strand-agnostic (Picard-like for FR pairs; auditor's convention)
  st = (start, end, R1 strand) strand-aware (keeps both strands of one duplex as two)
Also library-wide duplicate fraction on chr14:30-35 Mb under both keys.
Usage: python v_ring1b_keys.py OUT.tsv name=path ..."""
import sys
from v_count import fragments, CORE, LD, PR, RR
import pysam


def main():
    out = sys.argv[1]
    rows = []
    for arg in sys.argv[2:]:
        name, path = arg.split("=", 1)
        bam = pysam.AlignmentFile(path)
        row = {"library": name}
        sets = {k: {w: set() for w in ("core", "Ld", "pr", "R")} for k in ("ns", "st")}
        raw = {w: 0 for w in ("core", "Ld", "pr", "R")}
        for s, e, rv in fragments(bam, "chr14", LD[0], RR[1]):
            m = (s + e) // 2
            for w, (a, b) in (("core", CORE), ("Ld", LD), ("pr", PR), ("R", RR)):
                if a <= m < b:
                    raw[w] += 1
                    sets["ns"][w].add((s, e))
                    sets["st"][w].add((s, e, rv))
        for w in raw:
            row[f"raw_{w}"] = raw[w]
            row[f"ns_{w}"] = len(sets["ns"][w])
            row[f"st_{w}"] = len(sets["st"][w])
        n, ns, st = 0, set(), set()
        for s, e, rv in fragments(bam, "chr14", 30_000_000, 35_000_000, pad=0):
            n += 1
            ns.add((s, e))
            st.add((s, e, rv))
        row.update({"lw_raw": n, "lw_dup_ns": round(1 - len(ns) / n, 4), "lw_dup_st": round(1 - len(st) / n, 4)})
        rows.append(row)
        print(row, flush=True)
    keys = list(rows[0].keys())
    with open(out, "w") as f:
        f.write("\t".join(keys) + "\n")
        for r in rows:
            f.write("\t".join(str(r[k]) for k in keys) + "\n")


if __name__ == "__main__":
    main()
