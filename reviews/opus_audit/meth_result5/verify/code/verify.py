# research/reviews/opus_audit/meth_result5/verify/code/verify.py
"""Independent verifier for audit unit meth_result5 (Methylation Result 5).

Written without reusing the auditor's code. Reads only raw lab inputs:
  * run-5 CG DMR BEDs (gene bodies, 1 kb promoters), 0-based half-open;
  * reference histone peak BEDs used by the lab (_shared_config.R);
  * MeCP2-GST DiffBind table (MeCP2_annotated.txt);
  * lab table diffbind_gene_level_all_marks.tsv (section 70 input);
  * Astra's adult gene count records (per-pool counts), for null contrasts;
  * TSS sets exported from TxDb knownGene 3.10.0 by export_tss.R.
Overlap and distance logic is reimplemented here with numpy on closed
intervals, following the lab's GRanges usage (BED start used directly as the
1-based start for chip peaks and gene bodies, as in _shared_config.R).

Usage: python verify.py <scratch dir with gene_tss.bed, tx_tss.bed> <out dir>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, spearmanr

SCR = Path(sys.argv[1])
OUT = Path(sys.argv[2])
ROOT = Path("/data2/codex")
REPO = ROOT / "repos/mariner_hi-c"
RES = REPO / "biomodal/downstream/modality/outputs/run-5/outputs_CG/Results"
GENE_DIR = RES / "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818"
PROM_DIR = RES / "gencode.vM25.mouse.promoters.annotation/DMR_20260402_192045"
PEAKS = REPO / "peaks/beds"
GST = REPO / "peaks/mecp2/MeCP2_annotated.txt"
LAB_TABLES = REPO / "biomodal/downstream/plots/visualizations/tables"
COUNTS = ROOT / "research/investigations/counts/results/adult_genes_records.tsv.gz"
out_rows = []


def rec(check, value, note=""):
    out_rows.append({"check": check, "value": value, "note": note})
    print(f"{check}: {value}  {note}")


# ---------------------------------------------------------------- helpers
def load_dmr(path):
    d = pd.read_csv(path, sep="\t")
    d.columns = ["chr", "start", "end", "nctx", "cov", "ctrl", "mut", "fc", "diff",
                 "stat", "p", "q", "annot", "gene"]
    d["chr"] = "chr" + d["chr"].astype(str).str.replace("^chr", "", regex=True)
    d["sig"] = d["q"] < 0.05
    return d


def dedup_min_q(d):
    # lab: group_by(gene) %>% slice_min(dmr_qvalue, n = 1, with_ties = FALSE)
    return d.sort_values("q", kind="stable").drop_duplicates("gene", keep="first")


def load_bed3(path):
    d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "s", "e"])
    return d


def any_overlap(q_chr, q_s, q_e, ref):
    """Closed-interval overlap flag of each query against ref (chr, s, e)."""
    out = np.zeros(len(q_chr), bool)
    for c, idx in pd.Series(np.arange(len(q_chr))).groupby(np.asarray(q_chr)):
        r = ref[ref.chr == c]
        if r.empty:
            continue
        rs = np.sort(r.s.to_numpy()); re_ = np.sort(r.e.to_numpy())
        qs = np.asarray(q_s)[idx.to_numpy()]; qe = np.asarray(q_e)[idx.to_numpy()]
        # number of ref with start <= qe minus number with end < qs
        n = np.searchsorted(rs, qe, side="right") - np.searchsorted(re_, qs, side="left")
        out[idx.to_numpy()] = n > 0
    return out


def dist_to_points(q_chr, q_s, q_e, pts):
    """Distance from closed interval to nearest 1-based point (0 if inside)."""
    out = np.full(len(q_chr), np.nan)
    for c, idx in pd.Series(np.arange(len(q_chr))).groupby(np.asarray(q_chr)):
        p = np.sort(pts[pts.chr == c].pos.to_numpy())
        if p.size == 0:
            continue
        qs = np.asarray(q_s)[idx.to_numpy()]; qe = np.asarray(q_e)[idx.to_numpy()]
        i = np.searchsorted(p, qs, side="left")  # first point >= qs
        right = np.where(i < p.size, p[np.minimum(i, p.size - 1)], np.inf)
        left = np.where(i > 0, p[np.maximum(i - 1, 0)], -np.inf)
        d_right = np.where(right <= qe, 0, right - qe - 1)
        d_left = qs - left - 1
        out[idx.to_numpy()] = np.minimum(d_right, d_left)
    return out


def classify(ov, dist, thr=2000):
    near = ~np.isnan(dist) & (dist <= thr)
    far = ~near
    s = np.full(len(dist), "Unmarked", dtype=object)
    ap = ov["K4me3"] & ~ov["K27me3"] & near
    rp = ~ap & ov["K27me3"] & ~ov["K27ac"] & near
    bv = ~ap & ~rp & ov["Biv"]
    pc = ~ap & ~rp & ~bv & ov["K27me3"] & far
    ae = ~ap & ~rp & ~bv & ~pc & ov["K27ac"] & far
    pe = ~ap & ~rp & ~bv & ~pc & ~ae & ov["K4me1"] & ~ov["K27ac"] & ~ov["K27me3"] & far
    for m, lab in ((ap, "Active_Promoter"), (rp, "Repressed_Promoter"), (bv, "Bivalent_Promoter"),
                   (pc, "Polycomb"), (ae, "Active_Enhancer"), (pe, "Poised_Enhancer")):
        s[m] = lab
    return s


chip = {k: load_bed3(PEAKS / f) for k, f in (
    ("K27ac", "H3K27acCerebellumLate2.bed"), ("K27me3", "H3K27me3CerebellumLate1.bed"),
    ("K4me1", "H3K4me1CerebellumLate1.bed"), ("K4me3", "H3K4me3CerebellumLate2.bed"),
    ("Biv", "Bivalent_Cerebellum_Late.bed"))}
gene_tss = pd.read_csv(SCR / "gene_tss.bed", sep="\t").assign(pos=lambda t: t.start0 + 1)
tx_tss = pd.read_csv(SCR / "tx_tss.bed", sep="\t").assign(pos=lambda t: t.start0 + 1)


def states(chr_, s, e, tss):
    ov = {k: any_overlap(chr_, s, e, v) for k, v in chip.items()}
    dist = dist_to_points(chr_, s, e, tss)
    return classify(ov, dist), ov, dist


# ------------------------------------------- 1. selection on significance
mc = dedup_min_q(load_dmr(GENE_DIR / "DMR_mc_control__mutant_20260402_191818.bed"))
hmc = dedup_min_q(load_dmr(GENE_DIR / "DMR_hmc_control__mutant_20260402_191818.bed"))
for lab, d in (("5mC", mc), ("5hmC", hmc)):
    x = 100 * d["diff"]; s = d["sig"]
    rec(f"{lab} genes tested (dedup)", len(d))
    rec(f"{lab} n significant", int(s.sum()))
    rec(f"{lab} sig increased", f"{int((x[s] > 0).sum())}/{int(s.sum())} = {100*(x[s] > 0).mean():.2f}%")
    rec(f"{lab} all >0", f"{int((x > 0).sum())}/{len(x)} = {100*(x > 0).mean():.2f}%")
    rec(f"{lab} mean pp sig / all", f"{x[s].mean():+.3f} / {x.mean():+.3f}")
    rec(f"{lab} median pp sig / all", f"{x[s].median():+.3f} / {x.median():+.3f}")
    rec(f"{lab} mean pp non-sig", f"{x[~s].mean():+.3f} (pct>0 {100*(x[~s] > 0).mean():.1f}%)")

# Lab section 05: symbol join of independently deduplicated significant records
cs = mc[mc.sig][["gene", "diff"]].merge(hmc[hmc.sig][["gene", "diff"]], on="gene", suffixes=("_m", "_h"))
q4 = int(((cs.diff_m > 0) & (cs.diff_h < 0)).sum())
rec("section05 co-significant (symbol join)", f"{q4}/{len(cs)} = {100*q4/len(cs):.2f}% Q4")

# Interval-paired quadrant from raw BEDs (same row = same interval)
rm = load_dmr(GENE_DIR / "DMR_mc_control__mutant_20260402_191818.bed")
rh = load_dmr(GENE_DIR / "DMR_hmc_control__mutant_20260402_191818.bed")
assert (rm[["chr", "start", "end", "gene"]].to_numpy() == rh[["chr", "start", "end", "gene"]].to_numpy()).all()
pm, ph = 100 * rm["diff"], 100 * rh["diff"]
both = rm.sig & rh.sig
for lab, msk in (("co-significant intervals", both), ("all tested intervals", np.ones(len(rm), bool))):
    a, b = pm[msk], ph[msk]
    q4 = int(((a > 0) & (b < 0)).sum()); n = int(msk.sum())
    exp = 100 * (a > 0).mean() * (b < 0).mean()
    rho = spearmanr(a, b).statistic
    rec(f"quadrant Q4 {lab}", f"{q4}/{n} = {100*q4/n:.2f}%", f"expected if independent {exp:.1f}%, rho {rho:.3f}")

# ------------------------------------------- 1b. null pool contrasts
cnt = pd.read_csv(COUNTS, sep="\t")
cnt = cnt[cnt["analysis"].astype(str) == "True"]
pools = [f"{g}-{p}" for g in ("ctrl", "mut") for p in ("F", "M", "F-B2", "M-B2")]
fr = {p: {m: cnt[f"evoC-Bap1-{p}_{m}"] / cnt[f"evoC-Bap1-{p}_total_c"] for m in ("mc", "hmc")} for p in pools}
rows = []
for i, a in enumerate(pools):
    for b in pools[i + 1:]:
        dm = 100 * (fr[a]["mc"] - fr[b]["mc"]); dh = 100 * (fr[a]["hmc"] - fr[b]["hmc"])
        ok = np.isfinite(dm) & np.isfinite(dh)
        ga, gb = a.split("-")[0], b.split("-")[0]
        pa, pb = a.split("-", 1)[1], b.split("-", 1)[1]
        kind = "within genotype" if ga == gb else ("genotype, matched sex x batch" if pa == pb else "genotype, unmatched")
        rows.append({"a": a, "b": b, "kind": kind, "n": int(ok.sum()),
                     "rho": spearmanr(dm[ok], dh[ok]).statistic,
                     "mean_dmC": dm[ok].mean(), "mean_dhmC": dh[ok].mean()})
nc = pd.DataFrame(rows)
nc.to_csv(OUT / "null_contrast_rho_all_pool_pairs.tsv", sep="\t", index=False, float_format="%.5g")
for k, t in nc.groupby("kind"):
    rec(f"pool-pair rho, {k}", f"n_contrasts={len(t)} range [{t.rho.min():.3f}, {t.rho.max():.3f}] median {t.rho.median():.3f}")

# ------------------------------------------- 2. gene-body and promoter states
gs, gov, gdist = states(mc.chr.to_numpy(), mc.start.to_numpy(), mc.end.to_numpy(), gene_tss)
mc = mc.assign(state=gs, dist=gdist)
mc[["gene", "chr", "start", "end", "state", "diff", "q", "sig"]].assign(K27me3=gov["K27me3"]).to_csv(OUT / "gene_states_reimplemented.tsv", sep="\t", index=False)
rec("gene bodies with TSS distance 0", f"{int((gdist == 0).sum())}/{len(mc)}", f"<=2kb: {int((gdist <= 2000).sum())}")
sig10 = mc[mc.sig]
tab10 = pd.crosstab(sig10.state, np.where(sig10["diff"] > 0, "Hyper", "Hypo"))
tab10.to_csv(OUT / "section10_counts_reimplemented.tsv", sep="\t")
print(tab10)
lab10 = pd.read_csv(LAB_TABLES / "chromatin_state_summary.tsv", sep="\t")
print("lab chromatin_state_summary.tsv:\n", lab10.to_string())

prom = load_dmr(PROM_DIR / "DMR_mc_control__mutant_20260402_192045.bed").drop_duplicates(["chr", "start", "end"])
ps, pov, pdist = states(prom.chr.to_numpy(), prom.start.to_numpy() + 1, prom.end.to_numpy(), tx_tss)
prom = prom.assign(state=ps, dist=pdist)
prom[["chr", "start", "end", "gene", "state", "diff", "q", "sig"]].to_csv(OUT / "promoter_states_reimplemented.tsv", sep="\t", index=False)
rec("promoter records unique intervals", len(prom), f"<=2kb from tx TSS: {int((pdist <= 2000).sum())}")
st_rows = []
for unit, d in (("gene body", mc), ("promoter 1kb", prom)):
    for s in ("Active_Promoter", "Repressed_Promoter", "Unmarked"):
        t = d[d.state == s]; x = 100 * t["diff"]
        up = int((t.sig & (x > 0)).sum()); dn = int((t.sig & (x < 0)).sum())
        st_rows.append({"unit": unit, "state": s, "n_tested": len(t), "sig_up": up, "sig_down": dn,
                        "pct_up_of_tested": 100 * up / len(t), "pct_down_of_tested": 100 * dn / len(t),
                        "pct_up_among_sig": 100 * up / max(up + dn, 1), "mean_pp": x.mean(),
                        "median_pp": x.median()})
st = pd.DataFrame(st_rows)
st.to_csv(OUT / "state_tables_all_tested_reimplemented.tsv", sep="\t", index=False, float_format="%.4g")
print(st.to_string())

# ------------------------------------------- 3. GST peaks vs Polycomb
g = pd.read_csv(GST, sep="\t", quoting=3, low_memory=False)
g["Fold"] = pd.to_numeric(g["Fold"]); g["FDR"] = pd.to_numeric(g["FDR"])
assert g[["Fold", "FDR"]].notna().all().all()
g["cls"] = np.select([(g.FDR < .05) & (g.Fold > 0), (g.FDR < .05) & (g.Fold < 0)], ["Up", "Down"], "NS")
rec("GST peaks tested", len(g), str(g.cls.value_counts().to_dict()))
gst_state, gst_ov, gst_dist = states(g.seqnames.to_numpy(), g.start.to_numpy(), g.end.to_numpy(), tx_tss)
g["state"] = gst_state
g["pc_broad"] = g.state.isin(["Repressed_Promoter", "Polycomb", "Bivalent_Promoter"])
g["k27me3"] = gst_ov["K27me3"]


def or2(case, comp, flag):
    a = int((case & flag).sum()); b = int((case & ~flag).sum())
    c = int((comp & flag).sum()); d = int((comp & ~flag).sum())
    o, p = fisher_exact([[a, b], [c, d]])
    return a, b, c, d, o, p


dn, ns, up = g.cls == "Down", g.cls == "NS", g.cls == "Up"
for flag_lab in ("pc_broad", "k27me3"):
    a, b, c, d, o, p = or2(dn, ns, g[flag_lab])
    rec(f"GST Down vs NS, {flag_lab}", f"{a}/{a+b} ({100*a/(a+b):.1f}%) vs {c}/{c+d} ({100*c/(c+d):.1f}%) OR {o:.3f}",
        f"Down share among flagged {100*a/(a+c):.2f}%")
    a, b, c, d, o, p = or2(dn, up, g[flag_lab])
    rec(f"GST Down vs Up, {flag_lab}", f"{a}/{a+b} vs {c}/{c+d} OR {o:.2f}",
        f"Down share among significant flagged {100*a/(a+c):.1f}%")
rec("GST Down peaks outside Polycomb-like states", f"{int((dn & ~g.pc_broad).sum())}/{int(dn.sum())}")
rec("GST Down per state", str(g[dn].state.value_counts().to_dict()))

# Conc-adjusted logistic check (independent of the MH decile choice)
import statsmodels.formula.api as smf
t = g[dn | ns].assign(y=lambda x: (x.cls == "Down").astype(int), pc=lambda x: x.pc_broad.astype(int))
m0 = smf.logit("y ~ pc", t).fit(disp=0)
m1 = smf.logit("y ~ pc + bs(Conc, df=6)", t).fit(disp=0)
rec("logit OR Down vs NS, pc_broad, unadjusted / Conc spline df6",
    f"{np.exp(m0.params['pc']):.3f} / {np.exp(m1.params['pc']):.3f}",
    f"95% CI adj [{np.exp(m1.conf_int().loc['pc', 0]):.3f}, {np.exp(m1.conf_int().loc['pc', 1]):.3f}] (peaks as units)")
# Conc of below-threshold Polycomb vs Unmarked
rec("median Conc pc_broad / Unmarked", f"{g.loc[g.pc_broad, 'Conc'].median():.3f} / {g.loc[g.state == 'Unmarked', 'Conc'].median():.3f}")
# Alternate coordinate convention for peaks (start+1)
gs2, gov2, _ = states(g.seqnames.to_numpy(), g.start.to_numpy() + 1, g.end.to_numpy(), tx_tss)
pc2 = pd.Series(gs2).isin(["Repressed_Promoter", "Polycomb", "Bivalent_Promoter"]).to_numpy()
a, b, c, d, o, p = or2(dn.to_numpy(), ns.to_numpy(), pc2)
rec("GST Down vs NS pc_broad, start+1 convention", f"{a}/{a+b} vs {c}/{c+d} OR {o:.3f}")
g[["seqnames", "start", "end", "Conc", "Fold", "FDR", "cls", "state"]].to_csv(
    OUT / "gst_peak_states_reimplemented.tsv.gz", sep="\t", index=False)
cmp = pd.read_csv("/data2/codex/research/reviews/opus_audit/meth_result5/results/gst_peaks_states.tsv.gz", sep="\t",
                  usecols=["chr", "start", "end", "chromatin_state"])
agree = (cmp.chromatin_state.to_numpy() == g.state.to_numpy()).mean()
rec("agreement with auditor's GST peak states (row order)", f"{100*agree:.3f}%")

# ------------------------------------------- 4. section 70 pooled rho
db = pd.read_csv(LAB_TABLES / "diffbind_gene_level_all_marks.tsv", sep="\t", quoting=3)
mg = g[g.SYMBOL.notna() & (g.SYMBOL != "")].groupby("SYMBOL").Fold.mean().rename("mecp2")
ma = db[["gene", "chr", "start", "end", "mc_diff", "hmc_diff", "mc_sig", "hmc_sig"]].merge(
    mg, left_on="gene", right_index=True, how="left")
ma = ma[np.isfinite(ma.mc_diff) & np.isfinite(ma.hmc_diff) & np.isfinite(ma.mecp2)].copy()
for c in ("mc_sig", "hmc_sig"):
    ma[c] = ma[c].astype(str).str.upper().eq("TRUE")
k3 = any_overlap(ma.chr.to_numpy(), ma.start.to_numpy(), ma.end.to_numpy(), chip["K27me3"])
ka = any_overlap(ma.chr.to_numpy(), ma.start.to_numpy(), ma.end.to_numpy(), chip["K27ac"])
ma["mark"] = np.select([k3 & ka, k3, ka], ["Bivalent", "FacHet", "Active"], "Neither")
rows70 = []
for mk, t in ma.groupby("mark"):
    dots = pd.concat([t.loc[t.mc_sig, ["mc_diff", "mecp2"]].rename(columns={"mc_diff": "x"}),
                      t.loc[t.hmc_sig, ["hmc_diff", "mecp2"]].rename(columns={"hmc_diff": "x"})])
    tm, th = t[t.mc_sig | t.hmc_sig], t
    rows70.append({"mark": mk, "n_dots": len(dots), "rho_pooled": spearmanr(dots.x, dots.mecp2).statistic,
                   "rho_mc_in_selection": spearmanr(tm.mc_diff, tm.mecp2).statistic,
                   "rho_hmc_in_selection": spearmanr(tm.hmc_diff, tm.mecp2).statistic,
                   "rho_mc_dots_only": spearmanr(t.loc[t.mc_sig, "mc_diff"], t.loc[t.mc_sig, "mecp2"]).statistic,
                   "rho_hmc_dots_only": spearmanr(t.loc[t.hmc_sig, "hmc_diff"], t.loc[t.hmc_sig, "mecp2"]).statistic,
                   "rho_mc_all": spearmanr(th.mc_diff, th.mecp2).statistic,
                   "rho_hmc_all": spearmanr(th.hmc_diff, th.mecp2).statistic})
r70 = pd.DataFrame(rows70)
r70.to_csv(OUT / "section70_rho_reimplemented.tsv", sep="\t", index=False, float_format="%.4f")
print(r70.to_string())
print(pd.read_csv(LAB_TABLES / "70_sig_category_by_mark_stats.tsv", sep="\t").to_string())

pd.DataFrame(out_rows).to_csv(OUT / "verify_key_numbers.tsv", sep="\t", index=False)
