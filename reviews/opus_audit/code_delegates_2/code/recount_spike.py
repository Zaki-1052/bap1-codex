# research/reviews/opus_audit/code_delegates_2/code/recount_spike.py
"""Independent recount of E. coli carry-over pairs and the mouse denominator from the spike delegate's BAMs.

Reads (read-only) /data2/codex/work/scratch/opus/spike/bam/<lib>.{nonmouse,cand_mm10,mouse_sub}.bam and the
per-library counts logs. Re-derives, without reusing summarize_spike.py:
  * E. coli concordant pairs on ecoli_MG1655 with min mate MAPQ >= 30 and margin = AS_nonmouse_pair - AS_mouse_pair
    >= 12, where AS_mouse_pair sums the primary mm10 AS of each mate and an unaligned mate scores
    floor(L) - 1 with floor(L) = -0.6 - 0.6 L (end-to-end default); excluded if the fragment overlaps the mask.
  * Variants: margin >= 0; 'strict' = no mate aligned to mm10 at all; unique fragment coordinates; no mask.
  * Mouse denominator: concordant read-1 records in mouse_sub.bam / subsampled pairs x trimmed pairs.
Then log2(mouse / E. coli) per library and the per-date mutant - control differences, for each variant.
"""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

S = Path("/data2/codex/work/scratch/opus/spike")
SP = Path("/data2/codex/research/investigations/ub_composition/spike")
OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2/results")
ECOLI = "ecoli_MG1655"


def log(*a):
    print(datetime.now(timezone.utc).isoformat(), *a, flush=True)


def ecoli_pairs(path):
    """Per read name: fragment start, end, min MAPQ, AS sum, for concordant pairs whose mates both hit ECOLI."""
    first = {}
    out = {}
    with pysam.AlignmentFile(str(path), "rb", check_sq=False) as f:
        for r in f:
            if r.flag & 0x904:
                continue
            if r.reference_name != ECOLI:
                continue
            q = r.query_name
            rec = (r.reference_start, r.reference_end, r.mapping_quality, r.get_tag("AS"), r.is_read1, r.flag & 0x2)
            if q in first:
                a = first.pop(q)
                assert a[4] != rec[4] and a[5] and rec[5], q
                out[q] = (min(a[0], rec[0]), max(a[1], rec[1]), min(a[2], rec[2]), a[3] + rec[3])
            else:
                first[q] = rec
    assert not first, f"{len(first)} unpaired E. coli mates in {path}"
    return out


def mouse_scores(path):
    """Per read name: summed mm10 AS over the two mates (unaligned mate: floor - 1) and number of aligned mates."""
    sc = {}
    with pysam.AlignmentFile(str(path), "rb", check_sq=False) as f:
        for r in f:
            if r.flag & 0x900:
                continue
            q = r.query_name
            if r.is_unmapped:
                L = len(r.query_sequence)
                v, aln = (-0.6 - 0.6 * L) - 1, 0
            else:
                v, aln = r.get_tag("AS"), 1
            s = sc.get(q, [0.0, 0, 0])
            s[0] += v
            s[1] += aln
            s[2] += 1
            sc[q] = s
    return sc


def main():
    mask = pd.read_csv(S / "refs/ecoli_mask.bed", sep="\t", header=None, names=["c", "s", "e", "k"])
    ms, me = mask.s.to_numpy(), mask.e.to_numpy()
    tab = pd.read_csv(SP / "expansion_libraries.tsv", sep="\t", dtype=str)
    rows = []
    for r in tab.itertuples():
        lib = r.library
        ep = ecoli_pairs(S / f"bam/{lib}.nonmouse.bam")
        mo = mouse_scores(S / f"bam/{lib}.cand_mm10.bam")
        n_trim, n_sub, n_cand = map(int, open(S / f"logs/{lib}.counts.tsv").read().split()[1:4])
        with pysam.AlignmentFile(str(S / f"bam/{lib}.mouse_sub.bam"), "rb", check_sq=False) as f:
            n_conc = sum(1 for x in f if x.is_read1 and x.is_proper_pair and not (x.flag & 0x904))
        mouse = n_conc / n_sub * n_trim
        names = list(ep)
        st = np.array([ep[q][0] for q in names]); en = np.array([ep[q][1] for q in names])
        mq = np.array([ep[q][2] for q in names]); asn = np.array([ep[q][3] for q in names], float)
        missing = [q for q in names if q not in mo or mo[q][2] != 2]
        assert not missing, f"{lib}: {len(missing)} E. coli candidates lack two mm10 records"
        asm = np.array([mo[q][0] for q in names]); naln = np.array([mo[q][1] for q in names])
        margin = asn - asm
        inmask = np.zeros(len(names), bool)
        for a, b in zip(ms, me):
            inmask |= (st < b) & (en > a)
        coords = st.astype(np.int64) * 10_000_000 + en
        base = (mq >= 30) & (margin >= 12)
        def uniq(sel):
            return int(np.unique(coords[sel]).size)
        rec = dict(library=lib, run=r.run, date=r.collection_date, genotype="mut" if "Mut" in lib else "ctrl",
                   mark=lib.split("Late")[0], n_trim=n_trim, n_sub=n_sub, n_conc_sub=n_conc, mouse=mouse,
                   ecoli_all_concordant=len(names),
                   primary=int((base & ~inmask).sum()),
                   margin0=int(((mq >= 30) & (margin >= 0) & ~inmask).sum()),
                   strict_no_mm10=int(((mq >= 30) & (naln == 0) & ~inmask).sum()),
                   nomask=int(base.sum()),
                   mapq0=int(((margin >= 12) & ~inmask).sum()),
                   primary_unique=uniq(base & ~inmask))
        rows.append(rec)
        log(rec)
    D = pd.DataFrame(rows)
    D.to_csv(OUT / "spike_recount_libraries.tsv", sep="\t", index=False, float_format="%.6g")
    orig = pd.read_csv(SP / "results/expansion/per_library_log2.tsv", sep="\t").set_index("library")
    D["orig_mouse"] = D.library.map(orig.mouse_pairs_est)
    D["orig_ecoli_masked"] = D.library.map(orig.ecoli_pairs_masked)
    D["orig_ecoli_unique_masked"] = D.library.map(orig.ecoli_unique_masked)
    print(D[["library", "mouse", "orig_mouse", "primary", "orig_ecoli_masked", "primary_unique", "orig_ecoli_unique_masked",
             "margin0", "strict_no_mm10", "nomask", "mapq0"]].to_string(index=False))
    out = []
    for v in ["primary", "margin0", "strict_no_mm10", "nomask", "mapq0", "primary_unique"]:
        D[f"l_{v}"] = np.log2(D.mouse / D[v])
        for mark, g in D.groupby("mark"):
            for d, h in g.groupby("date"):
                c, m = h[h.genotype == "ctrl"][f"l_{v}"], h[h.genotype == "mut"][f"l_{v}"]
                out.append(dict(variant=v, mark=mark, date=d, n_ctrl=len(c), n_mut=len(m), diff=m.mean() - c.mean()))
    E = pd.DataFrame(out)
    E.to_csv(OUT / "spike_recount_date_differences.tsv", sep="\t", index=False, float_format="%.5g")
    print(E.pivot_table(index=["mark", "date"], columns="variant", values="diff").round(4).to_string())
    print(E.groupby(["mark", "variant"])["diff"].mean().round(4).to_string())
    bad = (D.primary != D.orig_ecoli_masked) | ((D.mouse / D.orig_mouse - 1).abs() > 1e-6)
    if bad.any():
        print("DISAGREEMENT with original per_library_log2.tsv:")
        print(D[bad].to_string())
        sys.exit(1)


if __name__ == "__main__":
    main()
