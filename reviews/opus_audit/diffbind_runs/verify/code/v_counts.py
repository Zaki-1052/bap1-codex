# research/reviews/opus_audit/diffbind_runs/verify/code/v_counts.py
# Independent recount of FDR<0.05 calls by Fold sign in each DiffBind table
# (verifier for unit diffbind_runs). Reads tables directly; no auditor code used.
import sys, pandas as pd, numpy as np
DPA = "/data2/rs_256/workdir/DPA/"
MAR = "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/"
COLS = ["chr","start","end","width","strand","Conc","ConcA","ConcB","Fold","p","FDR"]
tables = {
 "adult_ub_401_original": DPA+"original/H2AK119ub_adult_BAP1/H2AK119ub_adult_BAP1_diffbind_results.txt",
 "adult_ub_401_v2": DPA+"fin_forfigures/H2AK119ub_adult_BAP1_v2/H2AK119ub_adult_BAP1_v2_diffbind_results.txt",
 "adult_ub_401_v3": DPA+"fin_forfigures/H2AK119ub_adult_BAP1_v3/H2AK119ub_adult_BAP1_v3_diffbind_results.txt",
 "adult_ub_full": MAR+"K119ub_diffbind_results_summit_appended_ap.txt",
 "p12_ub_401_aug25": DPA+"early/K119ub_P12_08052025/K119ub_P12_08052025_diffbind_results.txt",
 "p12_ub_401_may25": DPA+"early/H2AK119ub_early_BAP1/H2AK119ub_early_BAP1_diffbind_results.txt",
 "p12_ub_full_250823": DPA+"early/250823_Bap1_early_K119ub/250823_Bap1_early_K119ub_diffbind_results.txt",
 "adult_ac_401": DPA+"fin_forfigures/H3K27ac_adult_BAP1/H3K27ac_adult_BAP1_diffbind_results.txt",
 "adult_ac_full": MAR+"K27ac_diffbind_results_summit_appended_ap.txt",
 "p12_ac_401_aug25": DPA+"early/K27ac_P12_08052025/K27ac_P12_08052025_diffbind_results.txt",
 "p12_ac_401_may25": DPA+"early/H3K27ac_early_BAP1/H3K27ac_early_BAP1_diffbind_results.txt",
 "p12_ac_full_261031": DPA+"early/261031_P12_K27ac_fullpeak/261031_P12_K27ac_fullpeak_diffbind_results.txt",
 "adult_me3_401": DPA+"fin_forfigures/H3K27me3_adult_BAP1/H3K27me3_adult_BAP1_diffbind_results.txt",
 "adult_me3_full": MAR+"K27me3_diffbind_results_summit_appended_ap.txt",
 "p12_me3_401_aug25CT": DPA+"early/K27me3_P12_08052025_CT/K27me3_P12_08052025_CT_diffbind_results.txt",
 "p12_me3_401_may25": DPA+"early/H3K27me3_early_BAP1/H3K27me3_early_BAP1_diffbind_results.txt",
 "p12_me3_full_261031": DPA+"early/261031_P12_K27me3_fullpeak/261031_P12_K27me3_fullpeak_diffbind_results.txt",
}
def load(path):
    first = open(path).readline()
    if first.startswith("seqnames") or first.startswith("Summit_Chr"):
        d = pd.read_csv(path, sep="\t")
        if "Peak_Start" in d:
            d = d.rename(columns={"Peak_Chr":"chr","Peak_Start":"start","Peak_End":"end"})
        else:
            d = d.rename(columns={"seqnames":"chr"})
        d = d.rename(columns={"p.value":"p"})
        hdr = True
    else:
        d = pd.read_csv(path, sep="\t", header=None, names=COLS); hdr=False
    return d, hdr
def main():
  rows=[]
  for k,p in tables.items():
      d,hdr = load(p)
      sig = d.FDR < 0.05
      up = int((sig & (d.Fold>0)).sum()); dn = int((sig & (d.Fold<0)).sum())
      w = (d.end - d.start)  # as stored
      rows.append(dict(table=k, header=hdr, n=len(d), up=up, down=dn, calls=up+dn,
          down_pct_regions=round(100*dn/len(d),2), down_over_up=round(dn/up,3) if up else np.nan,
          sig_le=int((d.FDR<=0.05).sum()), min_width=int(d.width.min()), n_width_lt150=int((d.width<150).sum()),
          median_abs_fold_sig=round(float(d.Fold[sig].abs().median()),3) if sig.any() else np.nan,
          mean_abs_fold_all=round(float(d.Fold.abs().mean()),3)))
  out = pd.DataFrame(rows)
  pd.set_option("display.width",250); pd.set_option("display.max_columns",30)
  print(out.to_string(index=False))
  out.to_csv(sys.argv[1], sep="\t", index=False)

if __name__ == "__main__":
  main()