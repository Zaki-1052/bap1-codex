# research/reviews/opus_audit/settle_ctrl3/cre_marker.py
"""Math1-Cre transgene marker in every CUT&RUN library with a fragment parquet.

The Math1-Cre transgene carries Atoh1 enhancer sequence, so Cre carriers have extra
fragments mapping to the Atoh1 locus (the lab lists chr6:64,725,000-64,735,000 as
'Atoh1_locus' in repos/mariner_hi-c/tads/cre_artifact_blacklist.bed). For each library,
count MAPQ>=30 fragments with midpoint in that window and in a background of 1 Mb either
side (excluding the window), and report the density ratio. Also count the insertion-site
window chr8:49,660,000-49,835,000 against chr8 background.
This is an independent genotype marker (Cre status) to set beside the Bap1 recombination
ratio in bap1_floxed_coverage.tsv.
"""
import glob
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

OUT = Path(__file__).resolve().parent
META = Path("/data2/codex/research/investigations/fragments/results/public_metadata.tsv")
DIRS = ["/data2/codex/work/retained/fragments", "/data2/codex/work/retained/opus/fragments",
        "/data2/codex/work/retained/opus/fragments_me3_adult"]
MARKERS = {
    "atoh1": (6, 64725000, 64735000, 1_000_000),
    "insertion": (8, 49660000, 49835000, 2_000_000),
}


def mids(path, ch):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"], filters=[("ch", "=", ch)])
    left = t.column("left").to_numpy().astype(np.int64)
    mid = left + t.column("span").to_numpy().astype(np.int64) // 2
    return mid[t.column("mapq").to_numpy() >= 30]


def main():
    meta = pd.read_csv(META, sep="\t", dtype=str).set_index("run_accession")
    rows = []
    for d in DIRS:
        for p in sorted(glob.glob(f"{d}/*.parquet")):
            stem = Path(p).stem
            name = meta.loc[stem, "public_name"] if stem in meta.index else stem
            date = meta.loc[stem, "collection_date"] if stem in meta.index else ""
            row = {"library": name, "file": stem, "date": date}
            for key, (ch, s, e, pad) in MARKERS.items():
                m = mids(p, ch)
                inside = int(((m >= s) & (m < e)).sum())
                bg = int((((m >= s - pad) & (m < s)) | ((m >= e) & (m < e + pad))).sum())
                row[f"{key}_in"] = inside
                row[f"{key}_bg"] = bg
                row[f"{key}_density_ratio"] = (inside / (e - s)) / (bg / (2 * pad)) if bg else np.nan
            rows.append(row)
    df = pd.DataFrame(rows).sort_values("library")
    df.to_csv(OUT / "cre_marker.tsv", sep="\t", index=False)
    pd.set_option("display.width", 200)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
