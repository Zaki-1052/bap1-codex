# research/reviews/opus_audit/igg_new/code/characterize.py
"""Task part 1: characterize IgGnegCtrl1.bw and IgGnegCtrl2.bw (scale, naming, bin grid, read vs fragment
coverage, approximate fragment counts, sex chromosomes, top pileups).

Outputs: results/characterize_summary.tsv, results/isolated_events.tsv, results/top_bins.tsv,
results/top_10kb.tsv. Log to stdout.
"""
import datetime
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bwsum import CHROMS, IGG, cumulative  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "results"
GAP = 2000          # an "isolated event" is a run of nonzero intervals with >= GAP bp of zero on both sides
MAXEXT = 1000       # and total extent <= MAXEXT bp


def isolated_events(iv):
    a = np.asarray(iv, dtype=np.float64)
    a = a[a[:, 2] > 0]
    s, e, v = a[:, 0], a[:, 1], a[:, 2]
    gap_before = np.concatenate([[np.inf], s[1:] - e[:-1]])
    new_event = gap_before >= GAP
    eid = np.cumsum(new_event) - 1
    # also need gap after the event >= GAP: last interval of event followed by new_event or end
    df = pd.DataFrame({"eid": eid, "s": s, "e": e, "v": v, "area": v * (e - s),
                       "contig_break": np.concatenate([[False], (s[1:] > e[:-1]) & ~new_event[1:]])})
    g = df.groupby("eid")
    ev = pd.DataFrame({"start": g.s.min(), "end": g.e.max(), "binhits": g.area.sum() / 50,
                       "maxv": g.v.max(), "n_runs": g.contig_break.sum() + 1})
    ev["extent"] = ev.end - ev.start
    return ev[ev.extent <= MAXEXT]


def main():
    print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
    summ, events, tops, tops10 = [], [], [], []
    for name, path in IGG.items():
        bw = pyBigWig.open(path)
        h, chroms = bw.header(), bw.chroms()
        print(f"== {name} {path}\nheader {h}\nn_contigs {len(chroms)}; first names {list(chroms)[:5]}; "
              f"all start with 'chr': {all(c.startswith('chr') for c in chroms)}")
        sums, nint, on_grid, integer = {}, 0, 0, True
        for c, L in chroms.items():
            iv = bw.intervals(c)
            if iv is None:
                sums[c] = 0.0
                continue
            a = np.asarray(iv, dtype=np.float64)
            sums[c] = float((a[:, 2] * (a[:, 1] - a[:, 0])).sum())
            nint += len(a)
            inner = a[(a[:, 1] < L)]
            on_grid += int(((inner[:, 0] % 50 == 0) & (inner[:, 1] % 50 == 0)).sum())
            integer &= bool(np.all(a[:, 2] == np.round(a[:, 2])))
            if c in CHROMS:
                events.append(isolated_events(iv).assign(track=name, chrom=c))
                top = a[np.argsort(a[:, 2])[-40:]]
                tops += [dict(track=name, chrom=c, start=int(r[0]), end=int(r[1]), value=r[2]) for r in top]
                x, y = cumulative(bw, c)
                edges = np.arange(0, L + 10000, 10000, dtype=np.float64)
                w = np.diff(np.interp(edges, x, y))
                for k in np.argsort(w)[-20:]:
                    tops10.append(dict(track=name, chrom=c, start=int(edges[k]), end=int(edges[k + 1]), sum=w[k]))
        auto = sum(sums[c] for c in CHROMS)
        other = sum(v for c, v in sums.items() if c not in CHROMS + ["chrX", "chrY", "chrM"])
        rec = dict(track=name, md5_identical_to=("IgG_aligned_reads_ctrl.bw" if name.endswith("1") else "IgG_aligned_reads_mut.bw"),
                   header_sumData=h["sumData"], header_maxVal=h["maxVal"], n_contigs=len(chroms), n_intervals=nint,
                   frac_inner_intervals_on_50bp_grid=on_grid / nint, all_values_integer=integer,
                   sum_autosomes=auto, sum_chrX=sums.get("chrX", 0), sum_chrY=sums.get("chrY", 0), sum_chrM=sums.get("chrM", 0),
                   sum_random_Un=other, chrX_over_auto=sums.get("chrX", 0) / auto, chrY_over_auto=sums.get("chrY", 0) / auto)
        # approximate fragment (or read) counts: each read/fragment of length L adds 1 to every 50 bp bin it touches,
        # i.e. about (L + 49) value*bp to the track sum.
        for L in (42, 120, 150, 200, 250):
            rec[f"approx_units_if_len_{L}"] = auto / (L + 49)
        summ.append(rec)
        print(pd.Series(rec).to_string())
    S = pd.DataFrame(summ)
    S.to_csv(OUT / "characterize_summary.tsv", sep="\t", index=False)
    E = pd.concat(events)
    E.to_csv(OUT / "isolated_events.tsv.gz", sep="\t", index=False)
    for name, d in E.groupby("track"):
        print(f"\n== isolated events {name}: n={len(d)}")
        print("n_runs distribution:", d.n_runs.value_counts(normalize=True).sort_index().round(4).to_dict())
        one = d[d.n_runs == 1]
        print("single-run events: binhits distribution (top):", one.binhits.round(1).value_counts(normalize=True).head(10).round(4).to_dict())
        print("single-run events: maxv distribution:", one.maxv.value_counts(normalize=True).head(5).round(4).to_dict())
        print("single-run events with maxv==1: extent bp quantiles:", one[one.maxv == 1].extent.quantile([.05, .25, .5, .75, .95]).to_dict())
        two = d[d.n_runs == 2]
        print("two-run events: extent quantiles:", two.extent.quantile([.05, .25, .5, .75, .95]).to_dict())
    T = pd.DataFrame(tops).sort_values(["track", "value"], ascending=[True, False]).groupby("track").head(25)
    T.to_csv(OUT / "top_bins.tsv", sep="\t", index=False)
    T10 = pd.DataFrame(tops10).sort_values(["track", "sum"], ascending=[True, False]).groupby("track").head(25)
    tot = S.set_index("track").sum_autosomes
    T10["share_of_autosomal"] = T10["sum"] / T10.track.map(tot)
    T10.to_csv(OUT / "top_10kb.tsv", sep="\t", index=False)
    pd.set_option("display.width", 200)
    print("\n== top 50bp-grid intervals\n", T.to_string(index=False))
    print("\n== top 10 kb windows (autosomes)\n", T10.to_string(index=False))


if __name__ == "__main__":
    main()
