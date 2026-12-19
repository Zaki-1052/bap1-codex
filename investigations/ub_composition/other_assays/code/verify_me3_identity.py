# research/investigations/ub_composition/other_assays/code/verify_me3_identity.py
"""Compare the realigned public adult H3K27me3 runs with the laboratory's original Bowtie 2 logs.

The lab BAMs are gone, but their Bowtie 2 summaries remain in /data/rs_256/workdir/logs/. The lab used
Bowtie 2.4.2 after its own trimming; the realignment used fastp + Bowtie 2.5.4 on the same index.
Agreement of input pair counts (close, not equal, because trimming differs) and of concordant
alignment rates supports the public-name to lab-library correspondence. It cannot prove identity.
"""
import json
import re
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
LAB = Path("/data/rs_256/workdir/logs")
# Public name -> lab library stem, from collection dates, genotype and replicate numbering.
LAB_OF = {
    "H3K27me3LateCtrl1": "240103_index_5_BAP1_P68_ctrl_1_H3K27me3_S14_L001",
    "H3K27me3LateMut1": "240103_index_6_BAP1_P68_mut_1_H3K27me3_S15_L001",
    "H3K27me3LateCtrl2": "240725-index-9-BAP1-P51-ctrl-1-H3K27me3_S5_L007",
    "H3K27me3LateMut2": "240725-index-10-BAP1-P51-mut-1-H3K27me3_S6_L007",
    "H3K27me3LateCtrl3": "250401_index_5_Bap1_P60_ctrl3_H3K27me3_S35_L006",
    "H3K27me3LateMut3": "250401_index_6_Bap1_P60_mut3_H3K27me3_S36_L006",
    "H3K27me3LateCtrl4": "250401_index_7_Bap1_P60_ctrl4_H3K27me3_S37_L006",
    "H3K27me3LateMut4": "250401_index_8_Bap1_P60_mut4_H3K27me3_S38_L006",
}


def parse(text):
    total = int(re.search(r"(\d+) reads; of these", text).group(1))
    once = int(re.search(r"(\d+) \([\d.]+%\) aligned concordantly exactly 1 time", text).group(1))
    multi = int(re.search(r"(\d+) \([\d.]+%\) aligned concordantly >1 times", text).group(1))
    overall = float(re.search(r"([\d.]+)% overall alignment rate", text).group(1))
    return total, once / total, multi / total, overall


def main():
    rows = []
    for rec in sorted((HERE / "results/align_records").glob("*_complete.json")):
        d = json.loads(rec.read_text())
        name = d["label"]
        lab_txt = (LAB / f"{LAB_OF[name]}.bowtie2").read_text()
        lt, lo, lm, lov = parse(lab_txt)
        nt, no, nm, nov = parse(d["bowtie2_log"])
        rows.append(dict(public_name=name, srr=d["accession"], lab_library=LAB_OF[name], public_spots=d["raw_pairs"],
                         lab_input_pairs=lt, new_input_pairs=nt, lab_conc_once=lo, new_conc_once=no,
                         lab_conc_multi=lm, new_conc_multi=nm, lab_overall=lov, new_overall=nov))
    df = pd.DataFrame(rows)
    # Cross-check against every adult Bap1 H3K27me3 lab log from the same sequencing runs, including the
    # libraries that were not deposited: the lab input pair count closest below the public spot count.
    cand = sorted(set(LAB.glob("240103_index_[5-8]_*H3K27me3*.bowtie2")) | set(LAB.glob("240725-index-*H3K27me3*.bowtie2"))
                  | set(LAB.glob("250401_index_[5-8]_*H3K27me3*.bowtie2")) | set(LAB.glob("230927_i_[56]_*H3K27me3*.bowtie2")))
    parsed = {c.name.replace(".bowtie2", ""): parse(c.read_text()) for c in cand}
    for i, r in df.iterrows():
        # Candidates whose lab input pair count is within 3% below the public spot count (lab trimming
        # removes 0.7-2% of pairs), then the nearest concordant-unique alignment rate.
        near = {k: v for k, v in parsed.items() if 0.97 <= v[0] / r.public_spots <= 1.0}
        best = min(near, key=lambda k: abs(near[k][1] - r.new_conc_once))
        df.loc[i, "n_candidates_within_3pct"] = len(near)
        df.loc[i, "closest_lab_library"] = best
        df.loc[i, "assigned_is_closest"] = best == r.lab_library
        df.loc[i, "lab_input_over_public_spots"] = r.lab_input_pairs / r.public_spots
    df.to_csv(HERE / "results/me3_identity.tsv", sep="\t", index=False, float_format="%.5g")
    print(df.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
