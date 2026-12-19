# research/reviews/audit_methylation/gst_legacy_overlap.py
"""Reconstruct adult GST overlap Figure 4C, preserve the legacy and disjoint outcomes."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats.contingency import odds_ratio

ROOT = Path(__file__).resolve().parents[3]
DOWNSTREAM = ROOT / "repos/mariner_hi-c/biomodal/downstream"
PEAKS = ROOT / "repos/mariner_hi-c/peaks/mecp2"
TABLES = DOWNSTREAM / "plots/visualizations/tables"
DMR_FOLDER = DOWNSTREAM / "modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.genes.annotation/DMR_20260402_191818"
AUTOSOMES = [f"chr{x}" for x in range(1, 20)]


def read_dmr(mark):
    data = pd.read_table(DMR_FOLDER / f"DMR_{mark}_control__mutant_20260402_191818.bed")
    data = data.rename(columns={"Chromosome": "chr", "Start": "start", "End": "end", "Name": "gene"})
    data["chr"] = "chr" + data["chr"].astype(str)
    assert np.allclose(data.mean_mod_group_2 - data.mean_mod_group_1, data.mod_difference)
    data["direction"] = np.select(
        [(data.dmr_qvalue < .05) & (data.mod_difference > 0),
         (data.dmr_qvalue < .05) & (data.mod_difference < 0)],
        ["hyper", "hypo"], default="below_threshold"
    )
    return data


def intervals_hit(genes, peaks, inclusive=False):
    """Number of intersecting intervals from sorted start and end endpoints."""
    counts = np.zeros(len(genes), dtype=int)
    for chrom, rows in genes.groupby("chr").indices.items():
        sub = peaks.loc[peaks.chr == chrom]
        starts = np.sort(sub.start.to_numpy())
        ends = np.sort(sub.end.to_numpy())
        if inclusive:  # old GRanges code used both boundaries inclusive
            n_starts = np.searchsorted(starts, genes.end.to_numpy()[rows], side="right")
            n_ends = np.searchsorted(ends, genes.start.to_numpy()[rows], side="left")
        else:  # zero-based, half-open coordinates
            n_starts = np.searchsorted(starts, genes.end.to_numpy()[rows], side="left")
            n_ends = np.searchsorted(ends, genes.start.to_numpy()[rows], side="right")
        counts[rows] = n_starts - n_ends
    assert (counts >= 0).all()
    return counts


def effect_table(data, comparison, conditional=False):
    """Two gene-body methylation classes, two exclusive GST outcomes."""
    rows = []
    for group, sub in data.groupby("direction", sort=False):
        rows.append({"population": comparison, "methylation": group,
                     "N": len(sub), "up_only": (sub.gst_class == "up_only").sum(),
                     "down_only": (sub.gst_class == "down_only").sum(),
                     "both": (sub.gst_class == "both").sum(),
                     "neither": (sub.gst_class == "neither").sum(),
                     "num_GST_peak_supported": (sub.tested_count > 0).sum(),
                     "median_tested_count": sub.tested_count.median(),
                     "median_gene_length": (sub.end-sub.start).median()})
    counts = pd.DataFrame(rows)
    assert np.all(counts[["up_only", "down_only", "both", "neither"]].sum(axis=1) == counts.N)
    return counts


def make_ct(data, estimand):
    rows = []
    for direction in ("hyper", "hypo"):
        d = data.loc[data.direction == direction]
        up = (d.up_count > 0)
        down = (d.down_count > 0)
        if estimand == "legacy_events":
            row = [up.sum(), down.sum()]
        elif estimand == "any_up":
            row = [up.sum(), (~up).sum()]
        elif estimand == "any_down":
            row = [down.sum(), (~down).sum()]
        elif estimand == "up_only_given_unambiguous":
            row = [(up & ~down).sum(), (~up & down).sum()]
        else:
            raise ValueError(estimand)
        rows.append(row)
    return np.asarray(rows, dtype=int)


def odds_report(data, population, estimand):
    table = make_ct(data, estimand)
    sample_or = table[0, 0]*table[1, 1]/(table[0, 1]*table[1, 0])
    # For legacy_events the ordinary Fisher CI/p are retained solely to verify
    # the historical calculation on non-exclusive counts.
    result = odds_ratio(table)
    conditional_or = result.statistic
    ordinary_ci = result.confidence_interval()
    exact_p = stats.fisher_exact(table).pvalue
    lo, hi = ordinary_ci.low, ordinary_ci.high
    # Chromosome deletion interval assesses genomic influence, not animal variability.
    log_values = []
    auto = data[data.chr.isin(AUTOSOMES)]
    for chrom in AUTOSOMES:
        t = make_ct(auto[auto.chr != chrom], estimand).astype(float)
        if (t == 0).any():
            raise ValueError(f"Undefined OR at {chrom}: {t}")
        log_values.append(np.log(t[0, 0]*t[1, 1]/(t[0, 1]*t[1, 0])))
    log_values = np.asarray(log_values)
    t = make_ct(auto, estimand).astype(float)
    log_full_auto = np.log(t[0, 0]*t[1, 1]/(t[0, 1]*t[1, 0]))
    se = np.sqrt((len(log_values)-1)/len(log_values) * np.sum((log_values-log_values.mean())**2))
    width = stats.t.ppf(.975, len(log_values)-1) * se
    return {"population": population, "estimand": estimand,
            "hyper_event1": table[0, 0], "hyper_event2": table[0, 1],
            "hypo_event1": table[1, 0], "hypo_event2": table[1, 1],
            "sample_OR": sample_or, "conditional_OR": conditional_or,
            "ordinary_CI_low": lo, "ordinary_CI_high": hi, "ordinary_p": exact_p,
            "autosome_OR": np.exp(log_full_auto), "chr_omit_low": np.exp(log_full_auto-width),
            "chr_omit_high": np.exp(log_full_auto+width)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    dmr = read_dmr("mc")
    original = dmr.sort_values("dmr_qvalue", kind="stable").drop_duplicates("gene").copy()
    peaks = pd.read_table(PEAKS / "MeCP2_annotated.txt").rename(columns={"seqnames": "chr"})
    assert not peaks.duplicated(["chr", "start", "end"]).any()
    assert ((peaks.end - peaks.start + 1) == peaks.width).all()
    annotated_up = peaks[(peaks.FDR < .05) & (peaks.Fold > 0)]
    annotated_down = peaks[(peaks.FDR < .05) & (peaks.Fold < 0)]
    peak_sources = {}
    for name, anno in [("up", annotated_up), ("down", annotated_down)]:
        bed = pd.read_table(PEAKS / f"MeCP2_{name}.bed", header=None, names=["chr", "start", "end"])
        assert set(map(tuple, bed.to_numpy())) == set(map(tuple, anno[["chr", "start", "end"]].to_numpy()))
        peak_sources[name] = bed

    intervals = dmr.drop_duplicates(["chr", "start", "end", "gene"])
    selection = [
        ("legacy_q_dedup_inclusive", original, True),
        ("legacy_q_dedup_half_open", original, False),
        ("interval_records_half_open", intervals, False),
        ("interval_records_autosomal_half_open", intervals[intervals.chr.isin(AUTOSOMES)], False),
    ]
    all_summaries, all_odds = [], []
    for name, base, inclusive in selection:
        data = base.copy()
        # The original BED lists reproduce the 1-based closed DiffBind
        # coordinates. The legacy GRanges operation used them as inclusive
        # intervals, and also treated DMR coordinates as inclusive. For the
        # corrected comparison preserve the zero-based DMR interval and
        # convert only the GST start to zero-based, exclusive-right bounds.
        up, down, tested = peak_sources["up"], peak_sources["down"], peaks
        if not inclusive:
            up, down, tested = [d.assign(start=d.start-1) for d in (up, down, tested)]
        data["up_count"] = intervals_hit(base, up, inclusive)
        data["down_count"] = intervals_hit(base, down, inclusive)
        data["tested_count"] = intervals_hit(base, tested, inclusive)
        data["gst_class"] = np.select(
            [(data.up_count > 0) & (data.down_count > 0), data.up_count > 0, data.down_count > 0],
            ["both", "up_only", "down_only"], default="neither"
        )
        assert (data.tested_count >= data.up_count + data.down_count).all()
        keep = ["chr", "start", "end", "gene", "dmr_qvalue", "mod_difference",
                "direction", "up_count", "down_count", "tested_count", "gst_class"]
        data[keep].to_csv(args.output / f"{name}.tsv.gz", sep="\t", index=False)
        for pop, subset in [(name, data), (name+"_GST_tested", data[data.tested_count > 0])]:
            all_summaries.append(effect_table(subset, pop))
            for estimand in ("legacy_events", "any_up", "any_down", "up_only_given_unambiguous"):
                all_odds.append(odds_report(subset, pop, estimand))
    counts = pd.concat(all_summaries)
    legacy = counts[counts.population == "legacy_q_dedup_inclusive"].set_index("methylation")
    assert legacy.loc["hyper", "N"] == 7513 and legacy.loc["hypo", "N"] == 3262
    assert legacy.loc["hyper", ["up_only","both"]].sum() == 538
    assert legacy.loc["hyper", ["down_only","both"]].sum() == 142
    assert legacy.loc["hypo", ["up_only","both"]].sum() == 166
    assert legacy.loc["hypo", ["down_only","both"]].sum() == 225
    counts.to_csv(args.output / "overlap_categories.tsv", sep="\t", index=False)
    pd.DataFrame(all_odds).to_csv(args.output / "overlap_odds.tsv", sep="\t", index=False)
    print(legacy.to_string())
    print(pd.DataFrame(all_odds).query("population == 'legacy_q_dedup_inclusive'").to_string(index=False))


if __name__ == "__main__":
    main()
