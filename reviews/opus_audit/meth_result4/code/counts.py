# research/reviews/opus_audit/meth_result4/code/counts.py
"""Exact per-pool CG counts for every feature tested in the six run-5 annotation contexts.

Unit meth_result4 of the Opus closing audit (Methylation Result 4: DMR genomic contexts and sex).

For each context the tested features are the rows of the archived modality `dmr call` BED
(5mC and 5hmC files share coordinates; checked). Counts come from the adult per-CpG export
(repos/quant_CG_adult, merged strands, 1-based C position). Autosomes use Astra's packed
matrices (work/retained/quant/adult + work/retained/cg grid); chrX and chrY are read
directly from the Tabix-indexed export because the packed matrices hold autosomes only.

Site rule (reproduces modality --filter-context-depth 10, established by Astra in
investigations/counts/regional_check.py): a CpG is used if the mean over the 8 pools of
(num_modC + num_C) is >= 10. A CpG belongs to a feature if BED Start <= pos0 < BED End.

Outputs (one per context): results/counts_<context>.tsv.gz with lab fields and per-pool
mC, hmC, modC, N (= modC + C) sums; results/count_check.tsv compares site number,
mean coverage and both group differences with the archived BEDs.
"""
import sys, gzip, json, time
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
RES = Path("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results")
QUANT = Path("/data2/codex/repos/quant_CG_adult")
PACKED = Path("/data2/codex/work/retained/quant/adult")
GRID = Path("/data2/codex/work/retained/cg")
META = Path("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/metadata.tsv")

# Context -> archived DMR folder (the paths used in _shared_config.R).
CONTEXTS = {
    "genes": "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818",
    "promoters": "gencode.vM25.mouse.promoters.annotation/DMR_20260402_192045",
    "tss": "gencode.vM25.mouse.tss_region.annotation/DMR_20260402_192302",
    "cgi": "gencode.vM25.mouse.cpg_islands.annotation/DMR_20260402_191006",
    "shores": "gencode.vM25.mouse.cpg_shores.annotation/DMR_20260402_191531",
    "shelves": "gencode.vM25.mouse.cpg_shelves.annotation/DMR_20260402_191227",
}
AUTO = [str(i) for i in range(1, 20)]
PACKED_ORDER = ['evoC-Bap1-ctrl-F', 'evoC-Bap1-ctrl-F-B2', 'evoC-Bap1-ctrl-M', 'evoC-Bap1-ctrl-M-B2',
                'evoC-Bap1-mut-F', 'evoC-Bap1-mut-F-B2', 'evoC-Bap1-mut-M', 'evoC-Bap1-mut-M-B2']


def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, flush=True)


def read_bed(ctx, mark):
    d = RES / CONTEXTS[ctx]
    stamp = d.name.split("_", 1)[1]
    f = d / f"DMR_{mark}_control__mutant_{stamp}.bed"
    t = pd.read_csv(f, sep="\t", dtype={"Chromosome": str}, quoting=3)
    assert list(t.columns[:13]) == ["Chromosome", "Start", "End", "num_contexts", "mean_coverage",
                                    "mean_mod_group_1", "mean_mod_group_2", "mod_fold_change",
                                    "mod_difference", "test_statistic", "dmr_pvalue", "dmr_qvalue",
                                    "Annotation"], f
    return t, f


def regions(ctx):
    mc, fm = read_bed(ctx, "mc")
    hm, fh = read_bed(ctx, "hmc")
    assert len(mc) == len(hm)
    key = ["Chromosome", "Start", "End"]
    # Rows are written in the same order in both files; fail if not.
    assert (mc[key].to_numpy() == hm[key].to_numpy()).all(), ctx
    assert (mc.num_contexts.to_numpy() == hm.num_contexts.to_numpy()).all()
    r = mc[key + ["num_contexts", "mean_coverage"]].copy()
    r["name"] = mc["Name"] if "Name" in mc.columns else ""
    for m, t in [("mc", mc), ("hmc", hm)]:
        r[m + "_ctrl"] = t.mean_mod_group_1
        r[m + "_mut"] = t.mean_mod_group_2
        r[m + "_delta"] = t.mod_difference
        r[m + "_stat"] = t.test_statistic
        r[m + "_p"] = t.dmr_pvalue
        r[m + "_q"] = t.dmr_qvalue
    r["context"] = ctx
    r["row"] = np.arange(len(r))
    return r, [str(fm), str(fh)]


def packed(chrom):
    with np.load(PACKED / f"chr{chrom}.npz") as h:
        assert h["sample_id"].tolist() == PACKED_ORDER
        assert h["fields"].tolist() == ['num_mC', 'num_hmC', 'num_modC', 'num_C', 'num_total']
        raw = h["raw"]
    with np.load(GRID / f"chr{chrom}.npz") as h:
        pos = h["pos"]
    assert raw.shape == (len(pos), 8, 5)
    return pos, raw


def from_tabix(chrom):
    """Union of covered positions over the 8 exports for one chromosome (0-based C)."""
    per = []
    for sid in PACKED_ORDER:
        f = QUANT / f"{sid}.genome.modc_quant.tsv.gz"
        tb = pysam.TabixFile(str(f))
        rows = [l.split("\t") for l in tb.fetch(chrom)]
        tb.close()
        a = np.array([[int(x[1]), int(x[3]), int(x[4]), int(x[2]), int(x[5]), int(x[6])] for x in rows],
                     dtype=np.int64).reshape(-1, 6)
        assert all(x[7].strip() == "." for x in rows)
        per.append(a)
    pos = np.unique(np.concatenate([a[:, 0] for a in per])) - 1
    raw = np.zeros((len(pos), 8, 5), dtype=np.int64)
    for j, a in enumerate(per):
        k = np.searchsorted(pos, a[:, 0] - 1)
        assert np.array_equal(pos[k], a[:, 0] - 1)
        raw[k, j] = a[:, 1:]  # mC, hmC, modC, C, total
    return pos, raw


def aggregate(pos, arr, starts, ends):
    i = np.searchsorted(pos, starts, side="left")
    j = np.searchsorted(pos, ends, side="left")
    cum = np.zeros((len(pos) + 1, *arr.shape[1:]), dtype=np.int64)
    np.cumsum(arr, axis=0, out=cum[1:], dtype=np.int64)
    return j - i, cum[j] - cum[i]


def main():
    meta = pd.read_csv(META, sep="\t")
    ids = PACKED_ORDER
    assert set(ids) == set(meta.sample_id)
    tabs = {c: regions(c) for c in CONTEXTS}
    checks = []
    store = {c: [] for c in CONTEXTS}
    chroms = AUTO + ["X", "Y"]
    for chrom in chroms:
        log("chrom", chrom)
        pos, raw = packed(chrom) if chrom in AUTO else from_tabix(chrom)
        y = np.stack([raw[:, :, 0], raw[:, :, 1], raw[:, :, 2], raw[:, :, 2] + raw[:, :, 3]], axis=2)  # mC hmC modC N
        use = y[:, :, 3].mean(axis=1) >= 10
        p, yy = pos[use], y[use]
        for c, (t, _) in tabs.items():
            s = t[t.Chromosome.eq(chrom)]
            if len(s) == 0:
                continue
            n, cnt = aggregate(p, yy, s.Start.to_numpy(), s.End.to_numpy())
            cov = np.divide(cnt[:, :, 3].mean(axis=1), n, out=np.full(len(n), np.nan), where=n > 0)
            frac = np.divide(cnt[:, :, :2], cnt[:, :, 3:4], out=np.full(cnt[:, :, :2].shape, np.nan),
                             where=cnt[:, :, 3:4] > 0)
            gt = np.array(["mut" in sid for sid in ids])
            d = np.nanmean(frac[:, gt], axis=1) - np.nanmean(frac[:, ~gt], axis=1)
            o = s[["row"]].copy()
            o["new_sites"] = n
            o["new_cov"] = cov
            for k, m in enumerate(["mc", "hmc"]):
                o[f"new_{m}_delta"] = d[:, k]
            for j, sid in enumerate(ids):
                for k, f in enumerate(["mc", "hmc", "modc", "n"]):
                    o[f"{sid}|{f}"] = cnt[:, j, k]
            store[c].append(o)
            h = dict(context=c, chrom=chrom, n=len(s), site_mismatch=int((n != s.num_contexts.to_numpy()).sum()),
                     cov_mismatch=int((~np.isclose(cov, s.mean_coverage.to_numpy(), rtol=1e-8, atol=1e-8)).sum()))
            for m in ["mc", "hmc"]:
                err = np.abs(o[f"new_{m}_delta"].to_numpy() - s[f"{m}_delta"].to_numpy())
                h[m + "_mismatch_1e-8"] = int(np.nansum(err > 1e-8))
                h[m + "_max_abs_err"] = float(np.nanmax(err)) if np.isfinite(err).any() else np.nan
            checks.append(h)
    ck = pd.DataFrame(checks)
    ck.to_csv(OUT / "count_check.tsv", sep="\t", index=False)
    log("checks\n" + ck.groupby("context")[["n", "site_mismatch", "cov_mismatch", "mc_mismatch_1e-8", "hmc_mismatch_1e-8"]].sum().to_string())
    sources = {}
    for c, (t, files) in tabs.items():
        sources[c] = files
        o = pd.concat(store[c]).set_index("row")
        full = t.set_index("row").join(o, how="left")
        unmatched = full.new_sites.isna().sum()
        log(c, "rows", len(full), "rows on other contigs (no counts)", int(unmatched),
            sorted(full.loc[full.new_sites.isna(), "Chromosome"].unique().tolist()))
        full.reset_index().to_csv(OUT / f"counts_{c}.tsv.gz", sep="\t", index=False, float_format="%.12g")
    (OUT / "count_sources.json").write_text(json.dumps(sources, indent=1))


if __name__ == "__main__":
    main()
