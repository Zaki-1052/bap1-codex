# research/reviews/opus_audit/genotype_sweep_chromatin/count_parquet.py
"""Recount the adult public CUT&RUN fragment parquets (realigned from PRJNA1418631 with the lab
index; used by primary Opus in settle_ctrl3/) with the same windows as count_bam.py, raw and
collapsed on identical (left, span). Autosomes only are stored, so sex comes from the public
metadata. MAPQ>=30, assignment by fragment midpoint (left + span//2), as in settle_ctrl3.
The P12 and RING1B parquets are not recounted here because their source BAMs are counted
directly in count_bam.py.
"""
import glob
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

OUT = Path(__file__).resolve().parent
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
DIRS = ["/data2/codex/work/retained/fragments", "/data2/codex/work/retained/opus/fragments_me3_adult"]
CODE = {"chr14": 14, "chr6": 6, "chr8": 8}
import sys
sys.path.insert(0, str(OUT))
from count_bam import WIN  # noqa: E402


def main():
    meta = pd.read_csv(META, sep="\t", dtype=str).set_index("run_accession")
    rows = []
    for d in DIRS:
        for p in sorted(glob.glob(f"{d}/*.parquet")):
            run = Path(p).stem
            res = {"library": meta.loc[run, "public_name"], "run": run, "path": p,
                   "date": meta.loc[run, "collection_date"], "sex_meta": meta.loc[run, "sex"]}
            for chrom in ["chr14", "chr6", "chr8"]:
                t = pq.read_table(p, columns=["ch", "left", "span", "mapq"], filters=[("ch", "=", CODE[chrom])])
                left = t.column("left").to_numpy().astype(np.int64)
                span = t.column("span").to_numpy().astype(np.int64)
                keep = t.column("mapq").to_numpy() >= 30
                left, span = left[keep], span[keep]
                mid = left + span // 2
                for name, ivs in WIN.items():
                    for c, s, e in ivs:
                        if c != chrom:
                            continue
                        m = (mid >= s) & (mid < e)
                        res[f"frag_{name}"] = res.get(f"frag_{name}", 0) + int(m.sum())
                        res[f"col_{name}"] = res.get(f"col_{name}", 0) + len(set(zip(left[m].tolist(), span[m].tolist())))
            rows.append(res)
            print(res["library"], res["frag_core"], res["frag_Ldist"] + res["frag_prom"] + res["frag_R"], flush=True)
    pd.DataFrame(rows).to_csv(OUT / "parquet_counts.tsv", sep="\t", index=False)
    print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), "wrote", len(rows))


if __name__ == "__main__":
    main()
