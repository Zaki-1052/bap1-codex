# research/reviews/opus_audit/genotype_sweep_chromatin/analyze.py
"""Genotype sweep: does every chromatin library carry the Bap1 recombination state its label implies?

Inputs (this folder): libraries.tsv, bam_counts.tsv, parquet_counts.tsv, bigwig_counts.tsv,
calibration.tsv, fastq_counts.tsv (if present).

Retention. For library i in group G (mark x stage x count source), the reference is the pooled
core/flank counts of the other labelled controls in G that are not flagged. Retention = odds ratio
(core_i/flank_i)/(core_ref/flank_ref); 95% interval = exact conditional (Fisher) interval of the
2x2 table [[core_i, flank_i], [core_ref, flank_ref]], which carries the reference's own
uncertainty. Primary counts: fragments collapsed on identical position (BAM, parquet, FASTQ);
for bigwig-only libraries, effective fragments = units / k (k_raw = 6.245 units per raw fragment
from calibration.tsv; conservative k for Polycomb-factor libraries = RING1B k_col median).
Two flank definitions: flankA = Ldist+prom+R (primary's 20 kb), flankB = Ldist+R (shared
Bap1/Phf7 promoter and Bap1 exons 1-5 removed).

Pre-registered states from the interval (lo, hi), applied to each flank definition:
  deleted     hi < 0.8 and lo <= 0.45   (excludes intact; consistent with fl/fl recombination)
  partial     hi < 0.8 and lo > 0.45    (excludes both intact and the typical fl/fl level)
  intact      lo > 0.45 and hi >= 0.8   (excludes the typical fl/fl level)
  unresolved  lo <= 0.45 and hi >= 0.8  (too sparse to classify)
A label disagreement is flagged only when both flank definitions give a disagreeing state
(control: deleted/partial; mutant: intact/partial). Flagged controls are removed from the
reference and everything is recomputed (iterated to a fixed point).

Cre marker (within group only): Atoh1 window / 2 Mb flanks and chr8 insertion window / 4 Mb
flanks, density ratios. Called cre-like / cre-negative-like by the nearer (log scale) of the
leave-one-out medians of labelled controls (unflagged) and mutants, only where those medians
differ by >= 1.5-fold.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats.contingency import odds_ratio
from statsmodels.stats.contingency_tables import StratifiedTable

OUT = Path(__file__).resolve().parent
W = ["core", "Ldist", "prom", "R"]
POLYCOMB_FACTORS = {"RING1B", "RING1A", "EZH2", "SUZ12", "JARID2", "DNMT3A", "CTCF_PCI", "CTCF_NEB"}


def stage_norm(s):
    return {"P12_early": "P12", "late": "adult", "early": "P12"}.get(s, s)


def load():
    lib = pd.read_csv(OUT / "libraries.tsv", sep="\t")
    cal = pd.read_csv(OUT / "calibration.tsv", sep="\t")
    k_raw = cal.k_raw.median()
    k_pc = cal.loc[cal.mark == "RING1B", "k_col"].median()
    k_hist = cal.loc[cal.mark != "RING1B", "k_col"].median()
    rows = []
    # BAM
    bam = pd.read_csv(OUT / "bam_counts.tsv", sep="\t")
    lb = lib[lib.source == "bam"].set_index("library")
    for r in bam.itertuples():
        m = lb.loc[r.library]
        sex_ratio = r.chrY_frac / r.chrX_frac if r.chrX_frac else np.nan
        d = {"library": r.library, "mark": m["mark"], "stage": stage_norm(m["stage"]), "label": m["label"],
             "batch": m["batch"], "rep": m["rep"], "count_source": "bam_fragments_collapsed", "path": r.path,
             "flowcell_lane": r.flowcell_lane_first, "sex_metric": sex_ratio, "sex_metric_name": "chrY/chrX reads",
             "date": "", "sex_meta": ""}
        for x in W:
            d[x] = r._asdict()[f"col_{x}"]
            d[f"raw_{x}"] = r._asdict()[f"frag_{x}"]
        for x in ["atoh1_in", "atoh1_bg", "ins_in", "ins_bg"]:
            d[x] = r._asdict()[f"frag_{x}"]
        d["dup_frac"] = 1 - sum(d[x] for x in W) / max(1, sum(d[f"raw_{x}"] for x in W))
        rows.append(d)
    # parquet (adult public libraries)
    pq = pd.read_csv(OUT / "parquet_counts.tsv", sep="\t", dtype={"date": str})
    for r in pq.itertuples():
        mark = r.library.split("Late")[0].split("Ctrl")[0].split("Mut")[0]
        lab = "mut" if "Mut" in r.library else "ctrl"
        d = {"library": r.library, "mark": mark, "stage": "adult", "label": lab, "batch": r.date, "rep": r.library[-1],
             "count_source": "parquet_fragments_collapsed", "path": r.path, "flowcell_lane": "", "sex_metric": np.nan,
             "sex_metric_name": "", "date": r.date, "sex_meta": r.sex_meta}
        for x in W:
            d[x] = r._asdict()[f"col_{x}"]
            d[f"raw_{x}"] = r._asdict()[f"frag_{x}"]
        for x in ["atoh1_in", "atoh1_bg", "ins_in", "ins_bg"]:
            d[x] = r._asdict()[f"frag_{x}"]
        d["dup_frac"] = 1 - sum(d[x] for x in W) / max(1, sum(d[f"raw_{x}"] for x in W))
        rows.append(d)
    # bigwig-only
    bw = pd.read_csv(OUT / "bigwig_counts.tsv", sep="\t")
    lw = lib[(lib.source == "bigwig")].set_index("library")
    for r in bw[bw.role == "primary"].itertuples():
        m = lw.loc[r.library]
        mark = m["mark"]
        k = k_pc if mark in POLYCOMB_FACTORS else k_hist
        d = {"library": r.library, "mark": mark, "stage": stage_norm(m["stage"]), "label": m["label"],
             "batch": m["batch"], "rep": m["rep"], "count_source": f"bigwig_units/{k:.2f} (approx.)", "path": r.path,
             "flowcell_lane": "", "sex_metric": r.bw_chrY_over_chr19, "sex_metric_name": "chrY/chr19 bigwig units",
             "date": "", "sex_meta": "", "dup_frac": np.nan}
        for x in W:
            d[f"raw_{x}"] = int(round(r._asdict()[f"bw_{x}"] / k_raw))
            d[x] = int(round(r._asdict()[f"bw_{x}"] / k))
        for x in ["atoh1_in", "atoh1_bg", "ins_in", "ins_bg"]:
            d[x] = r._asdict()[f"bw_{x}"]
        rows.append(d)
    # FASTQ (260812), if present
    fq = OUT / "fastq_counts.tsv"
    if fq.exists():
        f = pd.read_csv(fq, sep="\t")
        lf = lib[lib.source == "fastq"].set_index("library")
        for r in f.itertuples():
            m = lf.loc[r.library]
            d = {"library": r.library, "mark": m["mark"], "stage": "unknown", "label": m["label"], "batch": m["batch"],
                 "rep": m["rep"], "count_source": "fastq_realigned_fragments_collapsed", "path": m["path"],
                 "flowcell_lane": r.flowcell_lane, "sex_metric": r.chrY_per_flank, "sex_metric_name": "chrY:0.7-1.4Mb / Bap1 flankA fragments",
                 "date": "", "sex_meta": "", "cre_pairs": r.cre_pairs, "total_pairs": r.total_pairs}
            for x in W:
                d[x] = r._asdict()[f"col_{x}"]
                d[f"raw_{x}"] = r._asdict()[f"frag_{x}"]
            for x in ["atoh1_in", "atoh1_bg", "ins_in", "ins_bg"]:
                d[x] = np.nan
            d["dup_frac"] = 1 - sum(d[x] for x in W) / max(1, sum(d[f"raw_{x}"] for x in W))
            rows.append(d)
    df = pd.DataFrame(rows)
    # public metadata (collection date, sex) for BAM libraries that are also public runs
    meta = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t",
                       dtype=str).set_index("public_name")
    pub = df.library.str.replace(r"^ATAC_(ctrl|mut)", r"ATAC\1", regex=True)
    hit = pub.isin(meta.index) & (df.date == "")
    df.loc[hit, "date"] = meta.loc[pub[hit], "collection_date"].values
    df.loc[hit, "sex_meta"] = meta.loc[pub[hit], "sex"].values
    df.loc[hit, "batch"] = df.loc[hit, "date"]
    df["rep"] = df["rep"].astype(str)
    # groups: mark x stage x source family (bigwig-only libraries kept apart from count-based ones)
    fam = np.where(df.count_source.str.startswith("bigwig"), "bigwig", "counts")
    df["group"] = df["mark"] + "|" + df["stage"] + "|" + fam
    # CTCF: pool both preparations so each control has a reference
    df.loc[df.mark.str.startswith("CTCF"), "group"] = "CTCF|adult|bigwig"
    return df, k_raw, k_pc, k_hist


def ci_or(a, b, c, d):
    """Odds ratio (a/b)/(c/d) with exact conditional 95% interval."""
    if b == 0 or c == 0 or d == 0:
        return np.nan, np.nan, np.nan
    r = odds_ratio([[int(a), int(b)], [int(c), int(d)]], kind="conditional")
    lo, hi = r.confidence_interval(0.95)
    return (a / b) / (c / d), lo, hi


def state(lo, hi):
    if np.isnan(lo):
        return "no_reference"
    if hi < 0.8:
        return "deleted" if lo <= 0.45 else "partial"
    return "intact" if lo > 0.45 else "unresolved"


def sc(x, phi):
    """Counts divided by a dispersion factor (quasi-binomial effective counts), rounded."""
    return int(round(x / phi))


def retention(df, flagged, prefix="", phi=1.0):
    out = {}
    for g, sub in df.groupby("group"):
        for i, r in sub.iterrows():
            ref = sub[(sub.label.isin(["ctrl", "wt_dev"])) & (sub.index != i) & (~sub.library.isin(flagged))]
            for fl, cols in [("A", ["Ldist", "prom", "R"]), ("B", ["Ldist", "R"])]:
                k, n = r[f"{prefix}core"], sum(r[f"{prefix}{c}"] for c in cols)
                K, N = ref[f"{prefix}core"].sum(), sum(ref[f"{prefix}{c}"].sum() for c in cols)
                est, lo, hi = ci_or(sc(k, phi), sc(n, phi), sc(K, phi), sc(N, phi)) if len(ref) else (np.nan,) * 3
                out.setdefault(i, {}).update({f"ret{fl}": est, f"ret{fl}_lo": lo, f"ret{fl}_hi": hi,
                                              f"state{fl}": state(lo, hi), f"n_ref{fl}": len(ref),
                                              f"core_ref": K, f"flank{fl}_ref": N})
    return pd.DataFrame.from_dict(out, orient="index")


def flag_of(r):
    sa, sb = r.stateA, r.stateB
    if r.label in ("ctrl", "wt_dev"):
        bad = {"deleted", "partial"}
        if sa in bad and sb in bad:
            return "control_not_intact"
    elif r.label == "mut":
        bad = {"intact", "partial"}
        if sa in bad and sb in bad:
            return "mutant_not_deleted"
    if sa == "unresolved" and sb == "unresolved":
        return "too_sparse"
    if "no_reference" in (sa, sb):
        return "no_same_mark_control"
    if sa == "unresolved" or sb == "unresolved":
        return "partly_resolved"
    return ""


def cre_calls(df, flagged):
    """Batch-aware: use same-batch labelled controls and mutants (other than the library) when the
    batch has at least one of each; otherwise the whole group."""
    out = {}
    for g, sub in df.groupby("group"):
        for marker, win, bgw in [("atoh1", 1e4, 2e6), ("ins", 1.75e5, 4e6)]:
            dens = (sub[f"{marker}_in"] / win) / (sub[f"{marker}_bg"] / bgw)
            for i, r in sub.iterrows():
                ok = (sub.index != i) & (~sub.library.isin(flagged))
                same = sub.batch.astype(str) == str(r.batch)
                cb = dens[ok & same & sub.label.isin(["ctrl", "wt_dev"])]
                mb = dens[ok & same & (sub.label == "mut")]
                if len(cb) and len(mb):
                    c, m, scope = cb, mb, "batch"
                else:
                    c = dens[ok & sub.label.isin(["ctrl", "wt_dev"])]
                    m = dens[ok & (sub.label == "mut")]
                    scope = "group"
                out.setdefault(i, {})[f"{marker}_scope"] = scope
                v = dens[i]
                call = ""
                if len(c) and len(m) and np.isfinite(v) and v > 0:
                    lc, lm = np.log(c.median()), np.log(m.median())
                    if abs(lm - lc) >= np.log(1.5):
                        call = "cre_like" if abs(np.log(v) - lm) < abs(np.log(v) - lc) else "cre_neg_like"
                    else:
                        call = "marker_not_informative"
                out.setdefault(i, {}).update({f"{marker}_ratio": v, f"{marker}_call": call,
                                              f"{marker}_ctrl_median": c.median() if len(c) else np.nan,
                                              f"{marker}_mut_median": m.median() if len(m) else np.nan})
    return pd.DataFrame.from_dict(out, orient="index")


def two_reference(df, flagged, phi=1.0):
    """Post hoc, mark-calibrated classification (added after the first results; recommended
    before them): odds ratio of each library against pooled unflagged controls (retB) and
    against the pooled other labelled mutants of its group (vsM). Classes from the two 95%
    intervals, required to agree for flank A and flank B."""
    out = {}
    for g, sub in df.groupby("group"):
        for i, r in sub.iterrows():
            refm = sub[(sub.label == "mut") & (sub.index != i) & (~sub.library.isin(flagged))]
            for fl, cols in [("A", ["Ldist", "prom", "R"]), ("B", ["Ldist", "R"])]:
                k, n = r["core"], sum(r[c] for c in cols)
                K, N = refm["core"].sum(), sum(refm[c].sum() for c in cols)
                est, lo, hi = ci_or(sc(k, phi), sc(n, phi), sc(K, phi), sc(N, phi)) if len(refm) and K > 0 else (np.nan,) * 3
                out.setdefault(i, {}).update({f"vsM{fl}": est, f"vsM{fl}_lo": lo, f"vsM{fl}_hi": hi})
    return pd.DataFrame.from_dict(out, orient="index")


def two_ref_class(r, fl):
    c_lo, c_hi = r[f"ret{fl}_lo"], r[f"ret{fl}_hi"]
    m_lo, m_hi = r[f"vsM{fl}_lo"], r[f"vsM{fl}_hi"]
    if np.isnan(c_lo) or np.isnan(m_lo):
        return "no_reference"
    below_c, above_c = c_hi < 1, c_lo > 1
    above_m, below_m = m_lo > 1, m_hi < 1
    if below_c and above_m:
        return "between"
    if below_c:
        return "mutant_level" if not below_m else "below_mutants"
    if above_m:
        return "control_level" if not above_c else "above_controls"
    return "unresolved"


def mh(tables):
    """Mantel-Haenszel pooled odds ratio over 2x2 strata [[core_i, flank_i], [core_ref, flank_ref]]."""
    t = [np.array(x, dtype=float) for x in tables if np.all(np.array(x)[1] > 0) and np.array(x)[0].sum() > 0]
    if not t:
        return np.nan, np.nan, np.nan, 0
    st = StratifiedTable(t)
    lo, hi = st.oddsratio_pooled_confint()
    return st.oddsratio_pooled, lo, hi, len(t)


def animal_groups(cur):
    """Candidate same-animal library groups and their stratified (Mantel-Haenszel) retention.
    Bases: K36 mouse tags (preparation records); 260430 and 260522 same-run factor sets (one
    label/replicate per factor, assumed one animal, unverified); P12 public libraries sharing
    collection date, sex, label and replicate number across ub/ac/me3 (unverified); 2024-07-25
    control libraries with a Cre-like marker (post hoc)."""
    groups = []
    k36 = pd.read_csv("/data2/codex/research/investigations/cohorts/results/k36_to_pools.tsv", sep="\t")
    for tag, sub in k36.groupby("tag"):
        libs = []
        for s in sub.itertuples():
            idx = int(s.submitted_label.split("index ")[1].split()[0])
            mk = "H3K36me2" if s.mark == "k36me2" else "H3K36me3"
            libs += list(cur.loc[(cur["mark"] == mk) & (cur.library.str.contains(f"_i{idx}_")), "library"])
        prep = sub.prep_name.iloc[0]
        groups.append((f"K36 mouse {tag} ({sub.sex.iloc[0]}, prep label {sub.condition.iloc[0]})", "preparation sheet tag", libs))
    for lab, idxs in [("ctrl", [1, 3, 5, 9]), ("mut", [2, 4, 6, 8, 10, 12, 14])]:
        libs = [l for l in cur.library if "260430" in l and any(f"_i{i}_" in l for i in idxs)]
        groups.append((f"260430 {lab} set", "same run, one library per factor (assumed one animal)", libs))
    for lab, idxs in [("ctrl1", [29, 33, 37, 41]), ("ctrl2", [31, 35, 39, 43]), ("mut1", [30, 34, 38, 42]),
                      ("mut2", [32, 36, 40, 44])]:
        libs = [l for l in cur.library if "260522" in l and any(f"_i{i}_" in l for i in idxs)]
        groups.append((f"260522 {lab} set", "same run, replicate label shared across factors (assumed one animal)", libs))
    p12 = cur[(cur.stage == "P12") & cur["mark"].isin(["H2AK119ub", "H3K27ac", "H3K27me3"]) & (cur.date != "")]
    for (d, s, lab, rep), sub in p12.groupby(["date", "sex_meta", "label", "rep"]):
        groups.append((f"P12 {d} {s} {lab}{rep}", "public metadata: same date, sex, label, replicate number (unverified)",
                       list(sub.library)))
    groups.append(("2024-07-25 Cre-like controls", "post hoc: same date and sex, Cre-like marker",
                   ["H2AK119ubLateCtrl3", "H3K27me3LateCtrl2"]))
    rows = []
    c = cur.set_index("library")
    for name, basis, libs in groups:
        libs = [l for l in libs if l in c.index]
        for fl, cols in [("B", ["Ldist", "R"]), ("A", ["Ldist", "prom", "R"])]:
            tabs = [[[c.loc[l, "core"], sum(c.loc[l, x] for x in cols)],
                     [c.loc[l, "core_ref"], c.loc[l, f"flank{fl}_ref"]]] for l in libs if c.loc[l, "state" + fl] != "no_reference"]
            est, lo, hi, n = mh(tabs)
            rows.append({"animal_group": name, "basis": basis, "flank": fl, "libraries": ",".join(libs),
                         "labels": ",".join(sorted(set(c.loc[libs, "label"]))), "n_strata": n,
                         "mh_retention": est, "lo": lo, "hi": hi, "state": state(lo, hi) if n else "no_reference",
                         "library_states": ",".join(f"{l}:{c.loc[l, 'state' + fl]}" for l in libs)})
    return pd.DataFrame(rows)


def ring1b_pairs():
    """RING1B within-run pairs under three counting conventions: samtools-style reads (both
    mates, duplicates kept; the convention of settle_ctrl3/pair_odds.py), raw read-1 fragments,
    and position-collapsed fragments."""
    b = pd.read_csv(OUT / "bam_counts.tsv", sep="\t").set_index("library")
    rows = []
    for name, c, m in [("p1 260810 i1/i2", "RING1B_260810_i1_ctrl", "RING1B_260810_i2_mut"),
                       ("p2 260810 i3/i4", "RING1B_260810_i3_ctrl", "RING1B_260810_i4_mut"),
                       ("p3 260810 i5/i6", "RING1B_260810_i5_ctrl", "RING1B_260810_i6_mut"),
                       ("p4 260430 i9/i10", "RING1B_260430_i9_ctrl", "RING1B_260430_i10_mut")]:
        for conv, pre in [("reads_both_mates_with_dups", "read_"), ("fragments_raw", "frag_"), ("fragments_collapsed", "col_")]:
            for fl, cols in [("A", ["Ldist", "prom", "R"]), ("B", ["Ldist", "R"])]:
                mc, mf = b.loc[m, pre + "core"], sum(b.loc[m, pre + x] for x in cols)
                cc, cf = b.loc[c, pre + "core"], sum(b.loc[c, pre + x] for x in cols)
                est, lo, hi = ci_or(mc, mf, cc, cf)
                rows.append({"pair": name, "convention": conv, "flank": fl, "mut_core": mc, "mut_flank": mf,
                             "ctrl_core": cc, "ctrl_flank": cf, "odds_ratio": est, "lo": lo, "hi": hi,
                             "state": state(lo, hi)})
    return pd.DataFrame(rows)


MISMATCH_CLASS = {"ctrl": {"mutant_level", "between", "below_mutants"},
                  "mut": {"control_level", "between", "above_controls"}}


def cre_opposite(r):
    """Cre marker pointing away from the label. Atoh1 is used where informative; for the
    crosslinked RING1B BAM series (Atoh1 is a strong RING1B target) the chr8 insertion marker."""
    call = r.ins_call if r.group == "RING1B|adult|counts" else r.atoh1_call
    if r.label == "ctrl":
        return call == "cre_like"
    if r.label == "mut":
        return call == "cre_neg_like"
    return False


def verdict(r):
    """Final per-library verdict. A Bap1-locus disagreement (threshold flag on both flanks or a
    two-reference class on both flanks that points away from the label) counts as a mismatch only
    when the Cre marker also points away from the label ("corroborated")."""
    bap1_bad = r.flag in ("control_not_intact", "mutant_not_deleted") or r.class2 in MISMATCH_CLASS.get(r.label, set())
    cre_bad = cre_opposite(r)
    if r.label == "wt_dev":
        return "reference_wt" if r.class2 != "mutant_level" else "check"
    if bap1_bad and cre_bad:
        return "MISMATCH_corroborated"
    if bap1_bad:
        return "bap1_disagrees_cre_agrees_or_uninformative"
    consistent = ((r.label == "ctrl" and (r.class2 == "control_level" or (r.stateA == "intact" and r.stateB == "intact")))
                  or (r.label == "mut" and (r.class2 == "mutant_level" or (r.stateA == "deleted" and r.stateB == "deleted"))))
    if cre_bad:
        return "cre_marker_opposite_label" + ("_bap1_consistent" if consistent else "_bap1_unresolved")
    if consistent:
        return "consistent"
    if "no_reference" in (r.stateA, r.stateB):
        return "no_same_mark_control"
    return "unresolved_sparse"


def sex_calls(cur):
    """Within each group, split the log sex metric at its largest gap if that gap exceeds 2-fold."""
    out = pd.Series("", index=cur.index, dtype=object)
    for g, sub in cur.groupby("group"):
        v = np.log(sub.sex_metric.astype(float).clip(lower=1e-6)).dropna()
        if len(v) < 3:
            continue
        s = v.sort_values()
        gaps = s.diff().iloc[1:]
        if gaps.max() > np.log(2):
            cut = s.iloc[int(np.argmax(gaps.values))]  # last value below the gap
            out[s.index] = np.where(s > cut, "M", "F")
    return out


def main():
    df, k_raw, k_pc, k_hist = load()
    print(f"k_raw {k_raw:.3f}; k_col Polycomb factors {k_pc:.3f}; k_col histone {k_hist:.3f}")
    # Documented label conflicts kept out of every reference pool from the start:
    # H3K36me2 index 21 (S8) is "ctrl4" in the file name but "mut4" (mouse 3193) on the
    # preparation sheet (investigations/cohorts/README.md).
    documented = {"H3K36me2_260221_i21_adult_ctrl4"}
    flagged = set(documented)
    for it in range(8):
        cur = df.join(retention(df, flagged))
        cur["flag"] = cur.apply(flag_of, axis=1)
        cur = cur.join(cre_calls(df, flagged))
        cur = cur.join(two_reference(df, flagged))
        for fl in ["A", "B"]:
            cur[f"class2{fl}"] = cur.apply(lambda r: two_ref_class(r, fl), axis=1)
        cur["class2"] = np.where(cur.class2A == cur.class2B, cur.class2B, "flanks_disagree")
        cur["verdict"] = cur.apply(verdict, axis=1)
        new = documented | set(cur.loc[cur.flag.isin(["control_not_intact", "mutant_not_deleted"]) |
                                       cur.verdict.str.startswith("MISMATCH"), "library"])
        print(f"iteration {it}: excluded from references {sorted(new)}")
        if new == flagged:
            break
        flagged = new
    else:
        raise SystemExit("flagging did not converge")
    # sensitivity: counts divided by a dispersion factor of 2
    od = df.join(retention(df, flagged, phi=2.0)).join(two_reference(df, flagged, phi=2.0))
    for fl in ["A", "B"]:
        od[f"class2{fl}"] = od.apply(lambda r: two_ref_class(r, fl), axis=1)
    cur["class2_phi2"] = np.where(od.class2A == od.class2B, od.class2B, "flanks_disagree")
    cur["retB_phi2_lo"], cur["retB_phi2_hi"] = od.retB_lo, od.retB_hi
    cur["vsMB_phi2_lo"], cur["vsMB_phi2_hi"] = od.vsMB_lo, od.vsMB_hi
    raw = retention(df, flagged, prefix="raw_")
    raw = raw.rename(columns={c: f"rawcount_{c}" for c in raw.columns})
    cur = cur.join(raw[["rawcount_retA", "rawcount_retA_lo", "rawcount_retA_hi", "rawcount_retB", "rawcount_retB_lo",
                        "rawcount_retB_hi", "rawcount_stateA", "rawcount_stateB"]])
    cur["sex_call_data"] = sex_calls(cur)
    cur["excluded_from_reference"] = cur.library.isin(flagged)
    ag = animal_groups(cur)
    ag.to_csv(OUT / "animal_groups.tsv", sep="\t", index=False, float_format="%.4g")
    rp = ring1b_pairs()
    rp.to_csv(OUT / "ring1b_pairs.tsv", sep="\t", index=False, float_format="%.4g")
    # mark-level pooled mutant retention (mutants vs controls, both excluding the reference-excluded set), flank B
    lvl = []
    for g, sub in cur.groupby("group"):
        c = sub[(sub.label == "ctrl") & (~sub.library.isin(flagged))]
        m = sub[(sub.label == "mut") & (~sub.library.isin(flagged))]
        if len(c) and len(m):
            est, lo, hi = ci_or(m.core.sum(), (m.Ldist + m.R).sum(), c.core.sum(), (c.Ldist + c.R).sum())
            lvl.append({"group": g, "n_ctrl": len(c), "n_mut": len(m), "pooled_mut_retB": est, "lo": lo, "hi": hi,
                        "ctrl_core": c.core.sum(), "ctrl_flankB": (c.Ldist + c.R).sum(),
                        "mut_core": m.core.sum(), "mut_flankB": (m.Ldist + m.R).sum()})
    lvl = pd.DataFrame(lvl)
    lvl.to_csv(OUT / "mark_levels.tsv", sep="\t", index=False, float_format="%.4g")
    cur["flank_A"] = cur.Ldist + cur.prom + cur.R
    cur["flank_B"] = cur.Ldist + cur.R
    cur.to_csv(OUT / "genotype_chromatin_full.tsv", sep="\t", index=False, float_format="%.4g")
    compact = ["library", "mark", "stage", "label", "batch", "date", "sex_meta", "sex_call_data", "count_source",
               "core", "flank_A", "flank_B", "dup_frac", "retA", "retA_lo", "retA_hi", "retB", "retB_lo", "retB_hi",
               "stateA", "stateB", "flag", "vsMB", "vsMB_lo", "vsMB_hi", "class2", "class2_phi2", "verdict",
               "excluded_from_reference", "rawcount_retB", "rawcount_retB_lo", "rawcount_retB_hi", "atoh1_ratio",
               "atoh1_call", "atoh1_scope", "ins_ratio", "ins_call", "path"]
    if "cre_pairs" in cur:
        compact.insert(-1, "cre_pairs")
        compact.insert(-1, "total_pairs")
    cur.sort_values(["group", "label", "library"])[compact].to_csv(
        OUT / "genotype_chromatin.tsv", sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 400)
    show = ["library", "label", "core", "flank_B", "retB", "retB_lo", "retB_hi", "stateA", "stateB", "flag",
            "vsMB", "vsMB_lo", "vsMB_hi", "class2", "atoh1_ratio", "atoh1_call", "atoh1_scope", "sex_call_data", "verdict"]
    for g, sub in cur.sort_values(["label", "library"]).groupby("group"):
        print("==", g)
        print(sub[show].to_string(index=False, header=False, float_format=lambda x: f"{x:.3g}"))
    print(lvl.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
    print("flag counts:", cur.flag.value_counts().to_dict())
    print("class2 counts by label:\n", pd.crosstab(cur.label, cur.class2).to_string())
    print("verdict counts by label:\n", pd.crosstab(cur.verdict, cur.label).to_string())
    print(cur[~cur.verdict.isin(["consistent", "unresolved_sparse", "reference_wt"])][
        ["library", "label", "core", "flank_B", "retB", "retB_lo", "retB_hi", "vsMB", "vsMB_lo", "vsMB_hi", "class2",
         "class2_phi2", "atoh1_ratio", "atoh1_call", "ins_ratio", "ins_call", "verdict"]].to_string(
        index=False, float_format=lambda x: f"{x:.3g}"))
    print(ag[ag.flank == "B"][["animal_group", "labels", "n_strata", "mh_retention", "lo", "hi", "state"]].to_string(
        index=False, float_format=lambda x: f"{x:.3g}"))
    print(rp.to_string(index=False, float_format=lambda x: f"{x:.3g}"))


if __name__ == "__main__":
    sys.exit(main())
