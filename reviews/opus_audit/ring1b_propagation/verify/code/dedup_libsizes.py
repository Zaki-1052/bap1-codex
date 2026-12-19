# research/reviews/opus_audit/ring1b_propagation/verify/code/dedup_libsizes.py
"""Library totals for the library-size refit on deduplicated counts: autosomal proper-pair fragments with
min-mate MAPQ >= 15, with duplicates (all) and collapsed on (chromosome, left, span) (dedup), from Astra's
polycomb fragment parquets (all proper pairs from the same lab BAMs)."""
import pandas as pd, pyarrow.parquet as pq
FR = "/data2/codex/work/retained/polycomb/bam_fragments"
rows = []
for lab, f in [("ctrl1", "Ring1Bctrl1"), ("mut1", "Ring1Bmut1"), ("ctrl2", "Ring1Bctrl2"), ("mut2", "Ring1Bmut2"),
               ("ctrl3", "Ring1Bctrl3"), ("mut3", "Ring1Bmut3"), ("ctrl4", "Ring1Bctrl4"), ("mut4", "Ring1Bmut4")]:
    t = pq.read_table(f"{FR}/{f}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 15]
    n_all = len(t)
    n_dd = len(t.drop_duplicates(["ch", "left", "span"]))
    rows.append({"library": lab, "frag_all_q15": n_all, "frag_dedup_q15": n_dd, "dup_fraction": 1 - n_dd / n_all})
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv("/data2/codex/research/reviews/opus_audit/ring1b_propagation/verify/results/library_totals.tsv", sep="\t", index=False)
