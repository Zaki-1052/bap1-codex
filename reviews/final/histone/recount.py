# reviews/final/histone/recount.py
"""Recount uniquely mapped, nonredundant adult fragments at all developmental H2AK119ub peaks."""
import sys
from concurrent.futures import ThreadPoolExecutor
import pyarrow as pa
from common import (R, W, L, M, AUTO, COLUMNS, LENGTHS, Path, np, pd,
                    read, one, bed, hash_file, overlap_mask)

OUT = Path(__file__).resolve().parent
MASK = L / "workdir/Func_annotation_v2/mm10_permutation_mask.bed"
DPA = L / "workdir/DPA/Milo/261012_Milo_K119ub_ctrl_dev_diffbind"
CT = L / "workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
META = R / "investigations/masking/results"
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
sources = {}


def source(path):
    sources[path] = (path.stat().st_size, hash_file(path))
    return path


def save(table, name):
    table.to_csv(OUT / name, sep="\t", index=False, na_rep="NA",
                 compression={"method": "gzip", "mtime": 0} if name.endswith(".gz") else None)


def sites():
    v = read(source(one(DPA, "*results_ap.txt")))
    v["dev_id"] = np.arange(1, len(v) + 1)
    v = v[v.Peak_Chr.isin(AUTO)].copy()
    v["group"] = np.where(v.FDR >= .05, "other", np.where(v.Fold > 0, "up", "dn"))
    assert (v.loc[v.group != "other"].eval("(Conc_late-Conc_early)*Fold") > 0).all()
    v["chrom"], v["start"], v["end"] = v.Peak_Chr, v.Peak_Start - 1, v.Peak_End
    assert (v.width == v.end - v.start).all() and not v.duplicated(COLUMNS).any()
    mask = bed(source(MASK))
    v = v[~overlap_mask(v, mask)].copy()
    assert not overlap_mask(v, bed(source(M / "tads/cre_artifact_blacklist.bed"))).any()
    ac = overlap_mask(v, bed(source(CT / "K27ac_ctrl.bed")))
    me = overlap_mask(v, bed(source(CT / "K27me3_ctrl.bed")))
    v["state"] = np.select([ac & me, me, ac], ["both", "me3_only", "ac_only"], default="neither")
    assert v.group.value_counts().to_dict() == {"up": 12223, "dn": 12969, "other": 15091}
    print("Developmental full regions and adult control context\n", pd.crosstab(v.group, v.state))
    # Keep the same membership and mask for fixed-center sensitivity as for the full peak.
    v["region"] = "full"
    sub = v.loc[(v.Summit_Chr == v.chrom) & (v.Summit_End - v.Summit_Start == 400)
                & (v.Summit_End > v.start) & (v.Summit_Start <= v.end)].copy()
    sub["region"] = "summit"
    sub["start"] = sub.Summit_Start.astype(int) - 1
    sub["end"] = sub.Summit_End.astype(int)
    sub = sub[~overlap_mask(sub, mask)].copy()
    # Remove all tied summit addresses from this sensitivity to avoid counting a position twice.
    print("Summits with nonunique address", sub.duplicated(COLUMNS, keep=False).sum())
    sub = sub[~sub.duplicated(COLUMNS, keep=False)]
    z = pd.concat([v, sub], ignore_index=True)
    assert z.start.ge(0).all() and z.end.le(z.chrom.map(LENGTHS)).all()
    print("Intervals", z.groupby(["region", "group"]).size())
    return z[["dev_id", "region", *COLUMNS, "width", "Conc_early", "Conc_late", "Fold", "FDR", "group", "state"]]


def libraries():
    q = read(source(META / "paired_counts_ub_6.tsv"))
    w = read(source(META / "paired_counts_ub_3.tsv"))
    p = read(source(R / "investigations/fragments/results/public_metadata.tsv"))
    q = pd.concat([q, w[w["index"].eq("full")]], ignore_index=True).rename(columns={"index": "reference"})
    q = q.merge(p[["run_accession", "public_name", "age", "sex", "collection_date", "xml_title"]],
                left_on="run", right_on="run_accession", validate="m:1")
    q["pair"] = q.label.str[-1].astype(int)
    q["sample"] = q.run + "_" + q.reference
    assert q.assay.eq("H2AK119ub_late").all() and (q.public_name == q.label).all()
    assert q.xml_title.eq(q.assay + "_" + q.condition).all()
    assert q.groupby(["pair", "reference", "condition"]).size().eq(1).all()
    assert q.groupby("pair")[["age", "sex", "collection_date"]].nunique().eq(1).all().all()
    assert len(q) == 18 and q["sample"].is_unique and q.run.nunique() == 12
    assert q[q.reference.eq("lab")].unique.sum() == 207592597
    return q


def count(library, ranges):
    path = Path(library.path)
    if path.is_relative_to("/data2/codex/work"):
        path = W / path.relative_to("/data2/codex/work")
    assert hash_file(path) == library.source
    d = pd.read_parquet(path, columns=["ch", "left", "span", "mapq"], use_threads=False)
    assert len(d) == library.autosomes and d.ch.is_monotonic_increasing
    assert (d.mapq >= 30).sum() == library.q30
    cut = np.searchsorted(d.ch, np.arange(1, 21))
    result = np.full(len(ranges), -1, dtype=np.int32)
    n = 0
    for k, name in enumerate(AUTO):
        x = d.iloc[cut[k]:cut[k + 1]]
        assert x.ch.eq(k + 1).all()
        y = x[x.mapq.ge(30)].drop_duplicates(["left", "span"])
        assert y.span.gt(0).all()
        m = y.left.to_numpy("i8") + (y.span.to_numpy("i8") - 1) // 2
        n += len(m)
        sel = ranges[ranges.chrom.eq(name)]
        s = np.sort(m)
        result[sel.index] = np.searchsorted(s, sel.end) - np.searchsorted(s, sel.start)
        # Independently count twice-the-midpoint coordinates for a high and low signal interval.
        mid2 = 2*y.left.to_numpy("i8") + y.span.to_numpy("i8") - 1
        for i in [sel.index[result[sel.index].argmax()], sel.index[0], sel.index[-1]]:
            assert result[i] == np.count_nonzero((mid2 >= 2*ranges.at[i, "start"])
                                                 & (mid2 < 2*ranges.at[i, "end"]))
    print(library.sample, n, "high-quality autosomal midpoints,", result.sum(), "assignments", flush=True)
    assert n == library.unique and result.min() >= 0
    return library.sample, result


def main():
    print(sys.version, np.__version__, pd.__version__, pa.__version__)
    x, meta = sites(), libraries()
    with ThreadPoolExecutor(max_workers=4) as executor:
        values = dict(executor.map(lambda row: count(row, x), meta.itertuples()))
    assert set(values) == set(meta["sample"])
    save(pd.concat([x, pd.DataFrame(values)], axis=1), "counts.tsv.gz")
    save(meta, "libraries.tsv")
    save(pd.DataFrame([(f, *s) for f, s in sources.items()], columns=["source", "bytes", "sha256"]), "inputs.tsv")
    got = read(OUT / "counts.tsv.gz")
    for column in values:
        np.testing.assert_array_equal(got[column], values[column])
    print("PASS", len(x), len(values), hash_file(OUT / "counts.tsv.gz"))


if __name__ == "__main__":
    main()
