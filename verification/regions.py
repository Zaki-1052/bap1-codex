# verification/regions.py
"""Export the exact mm10 loci from the primary comparison. Retain all eight evaluation assignments.

From a separate copy of the research folder run python -B verification/regions.py.
The exported files do not replace the original weights or select new regions.
"""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
import check

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "regions"
STUDY = check.STUDIES / "regulatory_dna/results"
ARMS = {True: "KR", False: "Ac"}
SPLIT = ["early", "adult", "test_sex"]
COLUMNS = ["chrom", "start", "end", "window"]
COMPRESSION = {"method": "gzip", "mtime": 0}


def write(frame, file, header=True):
    frame.to_csv(OUTPUT / file, sep="\t", index=False, header=header, float_format="%.16g",
                 compression=COMPRESSION if file.endswith(".gz") else None)


def export():
    original = pd.read_parquet(check.STUDIES / "acquisition/results/windows.parquet")
    dna = pd.read_parquet(HERE / "window_dna.parquet")
    pd.testing.assert_frame_equal(original[["chrom", "start", "n"]], dna[["chrom", "start", "n"]])
    w = pd.read_parquet(STUDY / "gain_quadratic_main_weights.parquet")
    w = w[(w["mode"] == "core") & (w.model == "calibrated")].copy()
    assert w.direction.eq("gain").all() and w.contrast.eq("KR_vs_Ac").all()
    assert not w.duplicated(SPLIT + ["site"]).any() and (w.weight > 0).all()
    assert (w.groupby("site").case.nunique() == 1).all()
    check.near(w.groupby(SPLIT + ["case"]).weight.sum(), 1.)
    flags = w.groupby("site").case.first()
    q = original.loc[flags.index].copy()
    assert flags.equals(q.flag_both) and (~flags).equals(q.flag_ac_loss)
    assert (q.end == q.start + 500).all() and q.start.mod(500).eq(0).all()
    q["group"] = flags.map(ARMS)
    q["window"] = q.group + "_" + q.chrom + "_" + q.start.astype(str)
    q["site"] = q.index
    q["order"] = q.chrom.str[3:].astype(int)
    q = q.sort_values(["order", "start"])
    assert q.window.is_unique and not q.duplicated(["chrom", "start"]).any()
    lib = check.result("acquisition", "libraries.tsv").set_index("offset", drop=False)
    panel, ev, em = check.archives(lib)
    scores = check.scores(panel)
    # Use only the same 15% draw and identical strand coverage as the figure.
    eligible = panel["tail"].to_numpy().copy()
    for v in ev.values():
        eligible &= np.isfinite(v).all(axis=(1, 2))
    for v in em.values():
        eligible &= np.isfinite(v).all(axis=1)
    targets = panel.loc[eligible, ["chrom", "start", "pos0"]].copy()
    targets["panel_index"] = targets.index
    targets = targets.merge(q[["chrom", "start", "window", "site", "order"]], on=["chrom", "start"],
                            how="inner", validate="many_to_one").sort_values(["order", "pos0"])
    targets["end0"] = targets.pos0 + 1
    assert targets.panel_index.is_unique and not targets.duplicated(["chrom", "pos0"]).any()
    assert (targets.pos0 // 500 * 500 == targets.start).all()
    score_names = ["A", "B", "TM", "D1", "A21", "TM21"]
    targets[score_names] = scores[targets.panel_index]
    q["strand_CpGs"] = targets.groupby("site").size().reindex(q.index, fill_value=0)
    jobs = []
    names = []
    for e, a, sex, _, order in check.assignment_order(lib):
        field = f"w{e}{a}{sex}"
        names.append(field)
        g = w[(w.early == e) & (w.adult == a) & (w.test_sex == sex)].set_index("site")
        assert original.loc[g.index, f"gain{e}{a}"].all()
        q[field] = g.weight.reindex(q.index, fill_value=0)
        jobs.append([field, e, a, sex, *lib.loc[order, "sample_id"]])
    q["assignments"] = q[names].gt(0).sum(axis=1)
    q["mean_weight"] = q[names].mean(axis=1)
    assert q.assignments.between(1, 8).all()
    OUTPUT.mkdir(exist_ok=True)
    for group in ARMS.values():
        write(q.loc[q.group.eq(group), COLUMNS], f"{group}.bed", False)
    write(q[COLUMNS + ["group", "site", "n", "strand_CpGs", "gain_votes", "k4_d", "ring_d", "ac_d",
                       "assignments", "mean_weight", *names]], "windows.tsv.gz")
    write(targets[["chrom", "pos0", "end0", "window", "site", "panel_index", *score_names]], "CpGs.tsv.gz")
    write(pd.DataFrame(jobs, columns=["column", "early_screen", "adult_screen", "sex", "P12_control",
                                       "P12_mutant", "adult_control", "adult_mutant"]), "assignments.tsv")


def verify():
    # Re-read the exported text, starting with no workbook or row-order assumption.
    x = pd.read_table(OUTPUT / "windows.tsv.gz", float_precision="round_trip")
    cp = pd.read_table(OUTPUT / "CpGs.tsv.gz", float_precision="round_trip")
    maps = pd.read_table(OUTPUT / "assignments.tsv")
    assert len(x) == x.window.nunique() == 12328 and len(maps) == 8
    assert len(cp) == cp.panel_index.nunique() == x.strand_CpGs.sum()
    libraries = check.result("acquisition", "libraries.tsv")
    labs = libraries.set_index("sample_id").offset
    panel, ev, em = check.archives(libraries.set_index("offset", drop=False))
    columns = ["A", "B", "TM", "D1", "A21", "TM21"]
    source = panel.iloc[cp.panel_index].reset_index(drop=True)
    # Parquet stores these as int32 and the TSV reader chooses int64. Compare integer coordinates.
    assert cp.pos0.dtype.kind in "iu" and source.pos0.dtype.kind in "iu"
    np.testing.assert_array_equal(cp.pos0.to_numpy(), source.pos0.to_numpy())
    assert cp.chrom.equals(source.chrom)
    assert (cp.pos0 + 1 == cp.end0).all()
    check.near(cp[columns], check.scores(panel)[cp.panel_index], 1e-12)
    figure = pd.read_table(HERE / "figure_data.tsv").set_index(["arm", "item"], verify_integrity=True)
    dna = pd.read_parquet(HERE / "window_dna.parquet").loc[x.site].reset_index(drop=True)
    assert (dna.start == x.start).all() and (dna.chrom == x.chrom).all() and (dna.n == x.n).all()
    saved = pd.read_table(check.ROOT / "reviews/audit_primary/assignments.tsv")
    for arm in ARMS.values():
        sub = x[x.group == arm]
        bed = pd.read_table(OUTPUT / f"{arm}.bed", names=COLUMNS)
        pd.testing.assert_frame_equal(sub[COLUMNS].reset_index(drop=True), bed)
        block = cp.loc[cp.window.isin(sub.window)]
        print(arm, "distinct windows", len(sub), "distinct common positions", len(block),
              "represented windows", block.window.nunique())
        assert block.window.nunique() == (sub.strand_CpGs > 0).sum()
        check.near(sub.mean_weight.sum(), 1.)
        means = []
        fits = []
        for j in maps.itertuples(index=False):
            col = sub[j.column]
            check.near(col.sum(), 1.)
            ctr = labs[j.adult_control]
            mut = labs[j.adult_mutant]
            delta = dna.loc[sub.index, f"total{mut}"].astype(float) - dna.loc[sub.index, f"total{ctr}"].astype(float)
            means.append(col @ delta)
            hit = saved[(saved["mode"] == "core") & (saved.label == "all") & (saved.arm == arm)
                        & (saved.screen == 10*j.early_screen + j.adult_screen)
                        & (saved.pair == j.sex + str(3 - j.adult_screen))]
            assert len(hit) == 1
            selected = sub.loc[col.gt(0) & sub.strand_CpGs.gt(0)]
            assert (hit.windows.item(), hit.sites.item()) == (len(selected), selected.strand_CpGs.sum())
            check.near(hit.mass.item(), selected[j.column].sum())
            # Fit from the text coordinates, dividing each window's mass across its sampled sites.
            keep = block.merge(selected[["window", "strand_CpGs", j.column]], on="window", validate="m:1")
            i = keep.panel_index.to_numpy()
            y = np.concatenate([(ev[mut][i] - ev[ctr][i]), (em[mut][i] - em[ctr][i])[:, :, None]], axis=2)
            mass = (keep[j.column] / keep.strand_CpGs).to_numpy()
            fits.append(check.evaluate(keep[columns].to_numpy(), y, keep.chrom.str[3:].to_numpy(int), mass))
        summary = np.mean(fits, axis=0)
        for i, metric in enumerate(["mean", "slope"]):
            for k, assay in enumerate(["T", "M", "H", "EM"]):
                expected = figure.loc[(arm, f"{assay}_d_{metric}"), ["value", "lo", "hi"]]
                check.near(check.summarize(summary[:, i*4+k]), expected.to_numpy(float))
        print("Reproduced all eight figure estimates and intervals for", arm)
        check.near(round(float(np.mean(means)), 2), -8.76 if arm == "KR" else 4.46)
        print("Mean adult effect", np.mean(means), "per-assignment means", np.round(means, 4))
    names = ["KR.bed", "Ac.bed", "assignments.tsv", "windows.tsv.gz", "CpGs.tsv.gz"]
    rows = [hashlib.sha256((OUTPUT / n).read_bytes()).hexdigest() + "  " + n for n in names]
    (OUTPUT / "SHA256SUMS").write_text("\n".join(rows) + "\n")
    print("\n".join(rows))
    print("PASS all exported windows, held assignments, transferred site counts and weight sums")


if __name__ == "__main__":
    export()
    verify()
