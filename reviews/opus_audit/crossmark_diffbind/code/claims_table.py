# research/reviews/opus_audit/crossmark_diffbind/code/claims_table.py
# Assemble one row per claim: lab calls (all chromosomes and autosomes) and up/down calls in each
# recount arm. Reads results written by lab_tables.py, factorial.R and quiet_arm.R.
import sys
from pathlib import Path
import pandas as pd
RES = Path(__file__).resolve().parents[1] / "results"
CLAIM = {"K27me3_inK27ac": "4C/S7B H3K27me3 in ctrl H3K27ac peaks", "K27ac_inK27me3": "4H/S7D H3K27ac in ctrl H3K27me3 peaks",
         "ATAC_inK27ac": "S6G ATAC in ctrl H3K27ac peaks", "ATAC_inK27me3": "S6I ATAC in ctrl H3K27me3 peaks",
         "K27ac_inK27ac": "control: H3K27ac in own peaks", "K27me3_inK27me3": "control: H3K27me3 in own peaks"}

def main():
    lab = pd.read_csv(RES / "lab_tables_summary.tsv", sep="\t").set_index("table")
    q0 = pd.read_csv(RES / "factorial_summary_q0.tsv", sep="\t")
    q15 = pd.read_csv(RES / "factorial_summary_q15.tsv", sep="\t")
    qa = pd.read_csv(RES / "quiet_arm_summary.tsv", sep="\t")
    rows = []
    for an, desc in CLAIM.items():
        r = {"analysis": an, "claim": desc,
             "lab_all_chr": f"{lab.loc[an,'up_FDR05']}/{lab.loc[an,'down_FDR05']}"}
        s0 = q0[q0.analysis == an].set_index("arm"); s15 = q15[q15.analysis == an].set_index("arm")
        r["lab_autosomes"] = f"{s0.iloc[0].lab_up}/{s0.iloc[0].lab_down}"
        r["n_tested"] = int(s0.iloc[0].n_tested)
        for arm in s0.index:
            r[f"q0:{arm}"] = f"{s0.loc[arm,'up']}/{s0.loc[arm,'down']}"
        r["q15:D_full_g"] = f"{s15.loc['D_full_g','up']}/{s15.loc['D_full_g','down']}"
        for _, x in qa[qa.analysis == an].iterrows():
            r[f"q15:{x.arm}"] = f"{x.up}/{x.down}"
        r["depth_median_logFC"] = s0.loc["D_full_g", "median_logFC"]
        r["depth_frac_pos"] = s0.loc["D_full_g", "frac_logFC_pos"]
        r["quiet_dg_median_logFC"] = float(qa[(qa.analysis == an) & (qa.arm == "E_quiet_dg")].median_logFC.iloc[0])
        r["tmm_offset_vs_depth"] = s0.loc["E_tmm_g", "norm_offset_vs_full"]
        rows.append(r)
    out = pd.DataFrame(rows)
    out.to_csv(RES / "claims_table.tsv", sep="\t", index=False)
    print(out.T.to_string())

if __name__ == "__main__":
    sys.exit(main())
