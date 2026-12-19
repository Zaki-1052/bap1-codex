# research/reviews/opus_audit/astra_unreviewed/verify/code/v_local_rna.py
"""Verifier's independent recomputation of local_rna 170/541, -7.00 [-9.22,-4.78], 308/541,
and the auditor's F6 selection-batch numbers (-9.06 selecting, -8.24 all pairs, -7.42 held out).

Population rebuilt from acquisition/results/windows.parquet columns and the GENCODE vM25 GTF
(own parser; both '+/-2 kb of tile edges' and '+/-2 kb of tile center' tried).
Zero RNA from the archived per-library tile arrays (local_rna/results/tile_arrays/*.npz).
DNA effects: (a) the study column total_adult11; (b) my own recomputation from integer evoC counts
for batch 1 (selecting) and batch 2 (held out) and the P12->adult control screen used for gain11.
"""
import gzip, re, time, glob, numpy as np, pandas as pd
from scipy import stats

R = "/data2/codex/research/investigations"
W = "/data2/codex/work/retained"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/verify/results"
print("start", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), flush=True)

d = pd.read_parquet(f"{R}/acquisition/results/windows.parquet")
d["row"] = np.arange(len(d))
pop = d[(d.gain11) & (d.distal) & (~d.ring_tested) & (d.flag_k4) & (d.flag_ring)].copy()
print("dual-mark distal outside tested RING1B, gain11:", len(pop))

# GENCODE vM25 gene records
genes = []
with gzip.open("/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.split("\t", 8)
        if f[2] != "gene":
            continue
        genes.append((f[0], int(f[3]) - 1, int(f[4])))  # zero-based half-open
g = pd.DataFrame(genes, columns=["chrom", "start", "end"])
print("M25 gene records:", len(g))


def any_overlap(tiles, lo_off, hi_off, ref):
    out = np.zeros(len(tiles), bool)
    for chrom, sub in tiles.groupby("chrom"):
        gg = ref[ref.chrom == chrom]
        gs = gg.start.values; ge = gg.end.values
        for i, (a, b) in zip(sub.index, zip(sub[lo_off].values, sub[hi_off].values)):
            out[tiles.index.get_loc(i)] = np.any((gs < b) & (ge > a))
    return out


pop["lo_edge"] = pop.start - 2000; pop["hi_edge"] = pop.end + 2000
pop["lo_ctr"] = pop.start + 250 - 2000; pop["hi_ctr"] = pop.start + 250 + 2000
pop["body_edge"] = any_overlap(pop, "lo_edge", "hi_edge", g)
pop["body_ctr"] = any_overlap(pop, "lo_ctr", "hi_ctr", g)
print("no M25 gene within +/-2 kb of tile edges:", int((~pop.body_edge).sum()),
      "; of tile center:", int((~pop.body_ctr).sum()))

# RNA arrays
libs = sorted(glob.glob(f"{R}/local_rna/results/tile_arrays/RNAseqLate*.npz"))
assert len(libs) == 14, libs
core = np.zeros(len(d), np.int64); base4 = np.zeros(len(d), np.int64)
for p in libs:
    z = np.load(p)
    assert z["n"].shape == (len(d), 2) and z["b"].shape == (len(d), 2, 16)
    core += z["n"].sum(1)
    base4 += z["b"].sum(axis=(1, 2))
pop["core"] = core[pop.row.values]; pop["base4"] = base4[pop.row.values]


def jk(x, sel, chrom, stat):
    chs = sorted(set(chrom))
    full = stat(x, sel)
    loo = np.array([stat(x[chrom != c], sel[chrom != c]) for c in chs])
    se = np.sqrt((len(loo) - 1) / len(loo) * np.sum((loo - loo.mean()) ** 2))
    q = stats.t.ppf(0.975, len(chs) - 1)
    return full, full - q * se, full + q * se, len(chs)


res = []
for label, far in (("edge", ~pop.body_edge.values), ("center", ~pop.body_ctr.values)):
    s = pop[far]
    x = s.total_adult11.values; ch = s.chrom.values
    for zname, zsel in (("zero_core", s.core.values == 0), ("zero_4kb", s.base4.values == 0)):
        mean_sel = jk(x, zsel, ch, lambda v, z: v[z].mean())
        frac = jk(x, zsel, ch, lambda v, z: v[z].sum() / v.sum())
        rec = dict(definition=label, n=len(s), selection=zname, n_selected=int(zsel.sum()),
                   mean_selected=mean_sel[0], mean_lo=mean_sel[1], mean_hi=mean_sel[2],
                   mean_others=x[~zsel].mean(), signed_fraction=frac[0], frac_lo=frac[1], frac_hi=frac[2], jk_df=mean_sel[3] - 1)
        res.append(rec); print(rec, flush=True)
pd.DataFrame(res).to_csv(f"{OUT}/local_rna_zero.tsv", sep="\t", index=False)
far = pop[~pop.body_edge.values].copy()
far[["chrom", "start", "end", "row", "core", "base4", "total_adult11"]].to_csv(f"{OUT}/local_rna_far_tiles.tsv", sep="\t", index=False)

# ---- DNA from integer counts: selection screen (gain11) and the outcome by batch
lib = pd.read_csv(f"{R}/acquisition/results/libraries.tsv", sep="\t").sort_values("offset")
order = list(lib.sample_id)
tiles = d[["chrom", "start", "end", "row", "gain11", "total_adult11", "total_P1211", "n"]].copy()
recs = []
for chrom in [f"chr{i}" for i in range(1, 20)]:
    pos = np.load(f"{W}/cg/{chrom}.npz")["pos"]
    raw = {}
    for stage in ("adult", "P12"):
        z = np.load(f"{W}/quant/{stage}/{chrom}.npz")
        for i, sname in enumerate(z["sample_id"]):
            raw[str(sname)] = z["raw"][:, i, :]
    arr = np.stack([raw[sname] for sname in order], axis=1).astype(np.int64)
    den = arr[:, :, 2] + arr[:, :, 3]
    common = (den > 0).all(axis=1)
    cpos = pos[common]
    T = 100 * arr[common, :, 2] / den[common]
    cT = np.vstack([np.zeros((1, 16)), np.cumsum(T, 0)])
    t = tiles[tiles.chrom == chrom]
    lo = np.searchsorted(cpos, t.start.values, "left"); hi = np.searchsorted(cpos, t.end.values, "left")
    n = hi - lo
    m = np.where(n[:, None] > 0, (cT[hi] - cT[lo]) / np.maximum(n, 1)[:, None], np.nan)
    df = pd.DataFrame(m, columns=[f"T{j}" for j in range(16)]); df["row"] = t.row.values; df["n_mine"] = n
    recs.append(df)
    print(chrom, len(t), flush=True)
T = pd.concat(recs).set_index("row").loc[d.row.values]
T.to_csv(f"{OUT}/tile_T_L2.tsv.gz", sep="\t")
# offsets: P12 ctrl F-1 0, F-2 1, M-1 2, M-2 3; adult ctrl F 8 (b1), F-B2 9, M 10 (b1), M-B2 11; mut 12,13,14,15
b2 = ((T.T13 - T.T9) + (T.T15 - T.T11)) / 2
b1 = ((T.T12 - T.T8) + (T.T14 - T.T10)) / 2
allp = (b1 + b2) / 2
screen_11 = (T.T8 + T.T10) / 2 - (T.T0 + T.T2) / 2   # adult batch-1 controls minus P12 suffix-1 controls
cmp = pd.DataFrame({"row": d.row.values, "b2": b2.values, "b1": b1.values, "all": allp.values,
                    "screen11": screen_11.values, "total_adult11": d.total_adult11.values,
                    "gain11": d.gain11.values, "n_study": d.n.values, "n_mine": T.n_mine.values})
print("max |b2 - total_adult11|:", np.nanmax(np.abs(cmp.b2 - cmp.total_adult11)))
print("max |b1 - total_adult11|:", np.nanmax(np.abs(cmp.b1 - cmp.total_adult11)))
print("n equal:", (cmp.n_study == cmp.n_mine).mean())
print("max |my screen11 - study screen11|:", np.nanmax(np.abs(cmp.screen11.values - d.screen11.values)))
print("screen11>=20 vs gain11 agreement:", ((cmp.screen11 >= 20) == cmp.gain11).mean(),
      "; gain11 rows with screen11<20:", int((cmp.gain11 & ~(cmp.screen11 >= 20)).sum()))
# alternative screen using batch 2 / suffix 2 controls (should NOT match gain11 if selection is batch-1 only)
screen_22 = (T.T9 + T.T11) / 2 - (T.T1 + T.T3) / 2
print("screen22>=20 vs gain11 agreement:", ((screen_22.values >= 20) == cmp.gain11.values).mean())
fr = cmp.set_index("row").loc[far.row.values]
summ = dict(n=len(fr), held_out_b2=fr.b2.mean(), selecting_b1=fr.b1.mean(), all_pairs=fr["all"].mean(),
            study_total_adult11=fr.total_adult11.mean(), min_screen11=fr.screen11.min())
print(summ)
pd.DataFrame([summ]).to_csv(f"{OUT}/local_rna_batch_split.tsv", sep="\t", index=False)
# same split on the 170 zero-4kb tiles
z4 = far.base4.values == 0
fz = fr[z4]
print("zero-4kb tiles: n", len(fz), "b2", fz.b2.mean(), "b1", fz.b1.mean(), "all", fz["all"].mean())
print("end", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
