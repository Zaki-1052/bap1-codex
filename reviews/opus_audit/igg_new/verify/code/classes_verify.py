# research/reviews/opus_audit/igg_new/verify/code/classes_verify.py
"""Verifier (igg_new/verify): IgG class shares/enrichment under separate mask variants, and
fragment-based H2AK119ub class shares under the same masks (like-for-like b bound).
Inputs: scratch igg_bins50.npz (cache_bins.py), labels_50bp.npz (O1 encoding), lab blacklist
250123blacklist.bed, cre_artifact_blacklist.bed, adult H2AK119ub fragment parquets (MAPQ>=30, unique
on (ch,left,span), midpoint bin), public_metadata.tsv.
Outputs (results/): class_variants.tsv, b_bounds_verify.tsv; scratch: frag_1mb.npz (per-library
1 Mb readable-bin counts) for the megabase check.
"""
import numpy as np, pandas as pd, pyarrow.parquet as pq
CH = [f"chr{i}" for i in range(1, 20)]; BIN = 50
CL = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
S = "/data2/codex/work/scratch/opus_audit/igg_new_verify/"
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
c = np.load(S + "igg_bins50.npz")
lab = {ch: z[f"lab_{ch}"] for ch in CH}
def bedmask(path):
    d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    m = {ch: np.zeros(lab[ch].size, bool) for ch in CH}
    for r in d.itertuples():
        if r.chrom in m:
            m[r.chrom][r.start // BIN: (r.end - 1) // BIN + 1] = True
    return m
bl = bedmask("/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed")
cre = bedmask("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed")
print("blacklist bins (readable autosomal):", sum(int((bl[ch] & (lab[ch] < 7)).sum()) for ch in CH),
      "cre bins:", sum(int((cre[ch] & (lab[ch] < 7)).sum()) for ch in CH), flush=True)
igg = {g: {ch: c[f"{g}_{ch}"].astype(np.float64) for ch in CH} for g in ["igg1", "igg2"]}
def keep(variant, ch):
    k = lab[ch] < 7
    if "bl" in variant: k &= ~bl[ch]
    if "cre" in variant: k &= ~cre[ch]
    return k
variants = ["all", "bl", "cre", "bl+cre"]
rows = []
for v in variants:
    terr = np.zeros(7)
    for ch in CH:
        k = keep(v, ch); terr += np.bincount(lab[ch][k], minlength=7)
    for g in ["igg1", "igg2"]:
        # optional cap at the 99.99th percentile of bins in the mask
        allv = np.concatenate([igg[g][ch][keep(v, ch)] for ch in CH])
        cap = np.percentile(allv, 99.99); capnz = np.percentile(allv[allv > 0], 99.99)
        for capname, capval in [("nocap", np.inf), ("cap9999", cap), ("cap9999nz", capnz)]:
            s = np.zeros(7)
            for ch in CH:
                k = keep(v, ch); s += np.bincount(lab[ch][k], weights=np.minimum(igg[g][ch][k], capval), minlength=7)
            sh = s / s.sum(); tt = terr / terr.sum()
            rec = {"mask": v, "cap": capname, "capval": capval, "track": g}
            for i, cl in enumerate(CL):
                rec[f"share_{cl}"] = sh[i]; rec[f"enr_{cl}"] = sh[i] / tt[i]
            rec["share_quiet"] = sh[:2].sum(); rec["terr_quiet"] = tt[:2].sum(); rec["enr_quiet"] = sh[:2].sum() / tt[:2].sum()
            rec["enr_min"] = min(sh[i] / tt[i] for i in range(7)); rec["enr_max"] = max(sh[i] / tt[i] for i in range(7))
            rows.append(rec)
T = pd.DataFrame(rows); T.to_csv("results/class_variants.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(T[["mask", "cap", "track", "share_quiet_inter", "share_quiet", "terr_quiet", "enr_quiet", "enr_quiet_inter", "enr_bivalent", "enr_active", "enr_min", "enr_max"]].round(4).to_string(index=False), flush=True)
# fragment shares of the 12 adult H2AK119ub libraries under the same masks
M = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
M = M[M.public_name.str.startswith("H2AK119ubLate")]
MB = 1_000_000 // BIN
fr = []; mbc = {}
for r in M.itertuples():
    t = pq.read_table(f"/data2/codex/work/retained/fragments/{r.run_accession}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    cnt = {v: np.zeros(7) for v in variants}; mrows = []
    for ch_i, sub in t.groupby("ch"):
        ch = f"chr{int(ch_i)}"
        if ch not in lab: continue
        mid = np.minimum((sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN, lab[ch].size - 1)
        for v in variants:
            k = keep(v, ch)[mid]; cnt[v] += np.bincount(lab[ch][mid][k], minlength=7)
        kk = (lab[ch] < 7)[mid]
        mbc[(r.public_name, ch)] = np.bincount(mid[kk] // MB, minlength=lab[ch].size // MB + 1)
    for v in variants:
        sh = cnt[v] / cnt[v].sum()
        rec = {"lib": r.public_name, "geno": "mut" if "Mut" in r.public_name else "ctrl", "mask": v, "n": cnt[v].sum()}
        rec.update({f"s_{cl}": sh[i] for i, cl in enumerate(CL)}); fr.append(rec)
    print(r.public_name, int(cnt["all"].sum()), flush=True)
F = pd.DataFrame(fr); F.to_csv("results/ub_fragment_shares_masks.tsv", sep="\t", index=False)
np.savez_compressed(S + "frag_1mb.npz", **{f"{k[0]}|{k[1]}": v for k, v in mbc.items()})
# b bound b <= min_c s_c / g_c (control mean fragments; per library) with IgG shapes, same mask
B = []
for v in variants:
    terr = np.zeros(7)
    for ch in CH:
        k = keep(v, ch); terr += np.bincount(lab[ch][k], minlength=7)
    shapes = {"territory": terr / terr.sum()}
    for g in ["igg1", "igg2"]:
        for capname in ["nocap", "cap9999"]:
            rr = T[(T["mask"] == v) & (T.cap == capname) & (T.track == g)].iloc[0]
            shapes[f"{g}_{capname}"] = np.array([rr[f"share_{cl}"] for cl in CL])
    Fv = F[F["mask"] == v]
    sc = Fv[Fv.geno == "ctrl"][[f"s_{cl}" for cl in CL]].mean().to_numpy()
    for sname, g in shapes.items():
        rat = sc / g
        per = [ (Fv.iloc[j][[f"s_{cl}" for cl in CL]].to_numpy(float) / g).min() for j in range(len(Fv)) if Fv.iloc[j].geno == "ctrl"]
        B.append({"mask": v, "shape": sname, "bound_ctrl_mean": rat.min(), "binding_class": CL[int(rat.argmin())],
                  "bound_per_ctrl_lib_min": min(per), "bound_per_ctrl_lib_max": max(per)})
Bd = pd.DataFrame(B); Bd.to_csv("results/b_bounds_verify.tsv", sep="\t", index=False); print(Bd.round(4).to_string(index=False))
