# research/reviews/opus_audit/align_filters/code/build_tables.py
"""Build the library tables used by this unit (previously written by inline commands; saved here
and rerun so every input table is traceable).

Writes:
  code/public_count_jobs.txt   parquet, library name, kind for the 45 public adult libraries
  code/libraries.tsv           every library: mark, genotype, pair unit, source, parquet, note
  code/runs/*.tsv              DiffBind replay library tables (column, parquet, kind, condition, pair)
  <scratch>/adultub_fullpeak_union.bed and dbrep/adultub_fullpeak_labels.tsv
  <scratch>/dbrep/<run>_labels.tsv  lab FDR<0.05 calls by site index, for the three lab runs
Pairing rules: public libraries pair by collection date; MeCP2-GST by the sheet's Replicate column;
RING1B by index (1/2, 3/4, 5/6 in run 260810; 9/10 in run 260430); P12 H2AK119ub by replicate number.
"""
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

import sys
H0 = Path("/data2/codex/research/reviews/opus_audit/align_filters")
S0 = Path("/data2/codex/work/scratch/opus_audit/align_filters")
F = S0 / "frags"
# --check writes every table under <scratch>/rebuild/ instead, for comparison with the tables in use
CHECK = "--check" in sys.argv
H = S0 / "rebuild" if CHECK else H0
S = S0 / "rebuild" if CHECK else S0
for d in [H / "code/runs", S / "dbrep"]:
    d.mkdir(parents=True, exist_ok=True)
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
FRAGDIRS = ["/data2/codex/work/retained/fragments", "/data2/codex/work/retained/opus/fragments_me3_adult"]
MARKRE = r"^(H2AK119ubLate|H3K27acLate|H3K27me1Late|H3K4me3|H3K27me3Late)"
MECP2_SHEET = "/data2/rs_256/workdir/DPA/samplesheets/MeCP2_adult_Fall2025.csv"
RUNS = {"mecp2_adult": "/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final",
        "ring1b_3rep": "/data2/rs_256/workdir/DPA/fin_forfigures/260929_adult_Ring1B_3rep/260929_adult_Ring1B_3rep",
        "p12ub_250823": "/data2/rs_256/workdir/DPA/early/250823_Bap1_early_K119ub/250823_Bap1_early_K119ub"}
FULLPEAK = "/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{}.bed"


def public():
    m = pd.read_csv(META, sep="\t", dtype=str)
    m = m[m.public_name.str.match(MARKRE)]
    rows = []
    for r in m.itertuples():
        for d in FRAGDIRS:
            p = f"{d}/{r.run_accession}.parquet"
            if os.path.exists(p):
                rows.append({"parquet": p, "lib": r.public_name, "kind": "public", "pair": r.collection_date})
    return pd.DataFrame(rows)


def main():
    pub = public()
    pub[["parquet", "lib", "kind"]].to_csv(H / "code/public_count_jobs.txt", sep=" ", header=False, index=False)
    rows = [dict(lib=r.lib, mark=re.match(MARKRE, r.lib).group(1), genotype="mut" if "Mut" in r.lib else "ctrl",
                 pair=r.pair, source="public realigned (lab index, bowtie2 2.5.4; pair-min MAPQ)",
                 parquet=r.parquet, kind="public", note="") for r in pub.itertuples()]
    sh = pd.read_csv(MECP2_SHEET, encoding="utf-8-sig")
    jobs = pd.read_csv(H0 / "code/extract_jobs.txt", sep=" ", header=None, names=["bam", "lib"])
    for r in jobs.itertuples():
        if r.lib.startswith("MeCP2adult_"):
            sid = r.lib.split("_")[1]
            run = "250724" if "250724" in r.bam else "250917"
            rep = int(sh[sh.SampleID == sid].Replicate.iloc[0])
            rows.append(dict(lib=r.lib, mark="MeCP2GST_adult", genotype="mut" if "mut" in sid else "ctrl",
                             pair=f"{run}_rep{rep}", source="lab BAM", parquet=str(F / f"{r.lib}.parquet"), kind="lab", note=sid))
        elif r.lib.startswith("RING1B"):
            _, run, idx, gt = r.lib.split("_")
            idx = int(idx)
            pair = {1: "260810_p1", 2: "260810_p1", 3: "260810_p2", 4: "260810_p2", 5: "260810_p3", 6: "260810_p3",
                    9: "260430_p1", 10: "260430_p1"}[idx]
            note = "mutant retains floxed Bap1 DNA (settle_ctrl3)" if idx in (2, 4) else ""
            rows.append(dict(lib=r.lib, mark="RING1B_adult", genotype=gt, pair=pair, source="lab BAM",
                             parquet=str(F / f"{r.lib}.parquet"), kind="lab", note=note))
        elif r.lib.startswith("P12ub_"):
            sid = r.lib.split("_")[1]
            rows.append(dict(lib=r.lib, mark="H2AK119ub_P12", genotype="mut" if "mut" in sid else "ctrl",
                             pair=f"rep{sid[-1]}", source="lab BAM", parquet=str(F / f"{r.lib}.parquet"), kind="lab", note=sid))
    rows.append(dict(lib="RING1B_260430_9_ctrl", mark="RING1B_adult", genotype="ctrl", pair="260430_p1", source="lab BAM",
                     parquet=str(F / "RING1B_260430_9_ctrl.parquet"), kind="lab", note="lab says ignore 260430 pair"))
    libs = pd.DataFrame(rows)
    libs.to_csv(H / "code/libraries.tsv", sep="\t", index=False)
    # DiffBind replay tables
    (H / "code/runs").mkdir(exist_ok=True)
    pd.DataFrame({"column": sh.SampleID, "parquet": [str(F / f"MeCP2adult_{s}.parquet") for s in sh.SampleID], "kind": "lab",
                  "condition": sh.Condition, "pair": sh.Replicate}).to_csv(H / "code/runs/mecp2_adult.tsv", sep="\t", index=False)
    cols = ["ctrl1", "mut1", "ctrl2", "mut2", "ctrl3", "mut3"]
    pd.DataFrame({"column": cols, "parquet": [str(F / f"RING1B_260810_{i}_{'ctrl' if i % 2 else 'mut'}.parquet") for i in range(1, 7)],
                  "kind": "lab", "condition": [c[:-1] for c in cols], "pair": [c[-1] for c in cols]}).to_csv(H / "code/runs/ring1b_3rep.tsv", sep="\t", index=False)
    cols = ["ctrl1", "mut1", "ctrl2", "mut2", "ctrl3", "mut3", "ctrl4", "mut4"]
    pd.DataFrame({"column": cols, "parquet": [str(F / f"P12ub_{c}.parquet") for c in cols], "kind": "lab",
                  "condition": [c[:-1] for c in cols], "pair": [c[-1] for c in cols]}).to_csv(H / "code/runs/p12ub_250823.tsv", sep="\t", index=False)
    u = libs[libs.mark == "H2AK119ubLate"]
    pd.DataFrame({"column": u.lib, "parquet": u.parquet, "kind": "public", "condition": u.genotype, "pair": u.pair}).to_csv(
        H / "code/runs/adultub_fullpeak.tsv", sep="\t", index=False)
    # adult ub full-peak union and labels
    lab = pd.concat([pd.read_csv(FULLPEAK.format(k), sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"]).assign(call=k)
                     for k in ["up", "down", "invariant"]])
    un = lab[["chrom", "start", "end"]].sort_values(["chrom", "start"]).reset_index(drop=True)
    un.to_csv(S / "adultub_fullpeak_union.bed", sep="\t", header=False, index=False)
    un["site"] = np.arange(len(un))
    un.merge(lab, on=["chrom", "start", "end"], how="left")[["site", "chrom", "start", "end", "call"]].to_csv(
        S / "dbrep/adultub_fullpeak_labels.tsv", sep="\t", index=False)
    # lab call labels by site for the three lab runs
    for run, R in RUNS.items():
        nc = pd.read_csv(R + "_normalized_counts.csv")
        r = pd.read_csv(R + "_diffbind_results.txt", sep="\t").rename(columns={"seqnames": "chrom"})
        s = pd.DataFrame({"site": np.arange(len(nc)), "chrom": nc.seqnames, "start": nc.start, "end": nc.end})
        m = s.merge(r[["chrom", "start", "end", "Fold", "FDR"]], on=["chrom", "start", "end"], how="left")
        m["call"] = np.where(m.FDR < 0.05, np.where(m.Fold > 0, "up", "down"), "ns")
        m[["site", "chrom", "start", "end", "call"]].to_csv(S / f"dbrep/{run}_labels.tsv", sep="\t", index=False)
    print(libs.groupby(["mark", "genotype"]).size().unstack().to_string())


if __name__ == "__main__":
    main()
