# research/reviews/opus_audit/gst_young/verify/code/build_saf.py
"""Independent region file for the gst_young verifier.

Reads the lab's archived adult DiffBind table directly (not the auditor's regions file) and writes an
SAF for featureCounts: every adult region (all chromosomes, 1-based closed as DiffBind writes GRanges),
plus one whole-chromosome feature per chromosome (chr1-19, chrX) so the same featureCounts pass gives a
MAPQ>=15 fragment total per chromosome (library-size denominator independent of the auditor's HDF5 store).
Also prints the archived call counts (all chromosomes and autosomal) and region widths.
"""
import sys
from pathlib import Path

import pandas as pd

OUT = Path("/data2/codex/work/scratch/opus_audit/gst_young_verify")
RES = Path(__file__).resolve().parents[1] / "results"
ADULT = Path("/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt")
P13 = Path("/data2/rs_256/workdir/DPA/MeCP2/MeCP2_P13/MeCP2_P13_diffbind_diffbind_results.txt")
P12 = Path("/data2/rs_256/workdir/DPA/MeCP2/MeCP2_P12_260528/MeCP2_P12_260528_diffbind_results.txt")
# mm10 chromosome lengths (UCSC)
CHROMLEN = {"chr1": 195471971, "chr2": 182113224, "chr3": 160039680, "chr4": 156508116, "chr5": 151834684,
            "chr6": 149736546, "chr7": 145441459, "chr8": 129401213, "chr9": 124595110, "chr10": 130694993,
            "chr11": 122082543, "chr12": 120129022, "chr13": 120421639, "chr14": 124902244, "chr15": 104043685,
            "chr16": 98207768, "chr17": 94987271, "chr18": 90702639, "chr19": 61431566, "chrX": 171031299}
AUT = [f"chr{i}" for i in range(1, 20)]

rows = []
for name, p in (("adult", ADULT), ("p13", P13), ("p12", P12)):
    d = pd.read_csv(p, sep="\t")
    sig = d.FDR < 0.05
    aut = d.seqnames.isin(AUT)
    rows.append(dict(run=name, n_regions=len(d), n_aut=int(aut.sum()), width_median=float(d.width.median()),
                     width_min=int(d.width.min()), width_max=int(d.width.max()), min_fdr=float(d.FDR.min()),
                     calls=int(sig.sum()), up=int((sig & (d.Fold > 0)).sum()), down=int((sig & (d.Fold < 0)).sum()),
                     calls_aut=int((sig & aut).sum()), up_aut=int((sig & aut & (d.Fold > 0)).sum()),
                     down_aut=int((sig & aut & (d.Fold < 0)).sum()),
                     chroms=",".join(sorted(d.seqnames.unique(), key=lambda c: (len(c), c)))))
S = pd.DataFrame(rows)
S.to_csv(RES / "archived_runs.tsv", sep="\t", index=False)
print(S.to_string())

d = pd.read_csv(ADULT, sep="\t")
d["GeneID"] = d.seqnames + ":" + d.start.astype(str) + "-" + d.end.astype(str)
assert d.GeneID.is_unique
assert ((d.end - d.start + 1) == d.width).all()
saf = d[["GeneID", "seqnames", "start", "end"]].rename(columns={"seqnames": "Chr", "start": "Start", "end": "End"})
saf["Strand"] = "+"
whole = pd.DataFrame([dict(GeneID=f"WHOLE_{c}", Chr=c, Start=1, End=L, Strand="+") for c, L in CHROMLEN.items()])
pd.concat([saf, whole]).to_csv(OUT / "adult_regions_plus_whole.saf", sep="\t", index=False)
d[["GeneID", "seqnames", "start", "end", "width", "Conc", "Conc_mut", "Conc_ctrl", "Fold", "p.value", "FDR"]].to_csv(
    OUT / "adult_regions_lab.tsv", sep="\t", index=False)
print("SAF rows", len(saf) + len(whole), file=sys.stderr)
