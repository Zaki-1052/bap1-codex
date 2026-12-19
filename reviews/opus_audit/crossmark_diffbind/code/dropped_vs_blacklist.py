# research/reviews/opus_audit/crossmark_diffbind/code/dropped_vs_blacklist.py
# Which BED peaks are missing from each lab table, and are they the DiffBind default blacklist?
import pandas as pd, numpy as np, bioframe as bf
from pathlib import Path
RES = Path(__file__).resolve().parents[1] / "results"
DPA = "/data2/rs_256/workdir/DPA/"
bl = pd.read_csv(RES / "mm10_blacklist_greylistchip.bed", sep="\t", header=None, names=["chrom", "start", "end"]); bl["start"] -= 1  # 1-based -> 0-based
beds = {"inK27ac": DPA + "consensus_peaksets/220310index25H3K27acLatePeakRegions_subtracted.bed",
        "inK27me3": DPA + "consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed"}
tabs = {"K27me3_inK27ac": "in_K27ac/K27me3_inK27ac_Bap1_adult/K27me3_inK27ac_Bap1_adult_diffbind_results.txt",
        "ATAC_inK27ac": "in_K27ac/ATAC_inK27ac_Bap1/ATAC_inK27ac_Bap1_diffbind_results.txt",
        "K27ac_inK27ac": "in_K27ac/K27ac_inK27ac_Bap1_adult/K27ac_inK27ac_Bap1_adult_diffbind_results.txt",
        "K27ac_inK27me3": "in_K27me3/K27ac_inK27me3_Bap1_adult/K27ac_inK27me3_Bap1_adult_diffbind_results.txt",
        "ATAC_inK27me3": "in_K27me3/ATAC_inK27me3_Bap1/ATAC_inK27me3_Bap1_diffbind_results.txt",
        "K27me3_inK27me3": "in_K27me3/K27me3_inK27me3_Bap1_adult/K27me3_inK27me3_Bap1_adult_diffbind_results.txt"}
for name, p in tabs.items():
    t = pd.read_csv(DPA + p, sep="\t")
    k = "inK27ac" if name.endswith("inK27ac") else "inK27me3"
    b = pd.read_csv(beds[k], sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    b0 = b.copy(); b0["start"] = b0.start - 1        # DiffBind interval [start, end] 1-based closed
    b["bl"] = bf.count_overlaps(b0, bl)["count"].values > 0
    b["w"] = b.end - b.start
    keys = set(zip(t.seqnames, t.start, t.end)); b["kept"] = [x in keys for x in zip(b.chrom, b.start, b.end)]
    canon = ~b.chrom.str.contains("_|chrM")
    print(name, pd.crosstab([b.kept], [b.bl, canon], margins=True).to_string())
    rest = b[(~b.kept) & (~b.bl) & canon]
    print("   dropped, not blacklisted, canonical:", len(rest), "widths", rest.w.describe()[["min", "50%", "max"]].tolist())
    dconc = t.Conc_mut - t.Conc_ctrl; dis = np.sign(dconc) != np.sign(t.Fold)
    print("   Fold vs dConc sign disagreements", int(dis.sum()), "of which FDR<0.05:", int((dis & (t.FDR < 0.05)).sum()),
          "; median(Fold - dConc)", round(float((t.Fold - dconc).median()), 4))
