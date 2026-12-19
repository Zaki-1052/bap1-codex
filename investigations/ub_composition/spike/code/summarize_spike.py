# summarize_spike.py: classify non-mouse candidate pairs against full mm10, count E. coli and other
# non-mouse sources per library, describe E. coli coverage uniformity, hotspots and genotype-linked
# bins, summarize vector elements from the local pass, and compute preliminary within-date ratios.
# Usage: python -I summarize_spike.py <scratch_dir> <out_dir> <library_table>
import sys, os, math, collections
import numpy as np, pandas as pd, pysam
from scipy import stats

S, OUT, LIBTAB = sys.argv[1:4]
os.makedirs(OUT, exist_ok=True)
libs = pd.read_csv(LIBTAB, sep="\t")
libs["mark"] = libs["library"].str.replace(r"Late(Ctrl|Mut)\d+$", "", regex=True)
libs["genotype"] = np.where(libs["library"].str.contains("Mut"), "mut", "ctrl")
ECOLI, ECOLI_LEN, BIN = "ecoli_MG1655", 4641652, 10_000
MARGINS = [0, 6, 12, 24]          # non-mouse AS sum minus mouse pair score
PRIMARY_MARGIN, PRIMARY_MAPQ = 12, 30
mask = pd.read_csv(f"{S}/refs/ecoli_mask.bed", sep="\t", header=None, names=["chrom", "start", "end", "kind"])

def species(contig):
    if contig.startswith("yeast_"): return "yeast"
    if contig.startswith("fly_"): return "fly"
    if contig == ECOLI: return "ecoli"
    return contig

def min_score(length):  # bowtie2 end-to-end default L,-0.6,-0.6
    return -0.6 + -0.6 * length

def read_nonmouse(path):
    """One row per concordant pair: contig, fragment start/end (0-based half-open), min MAPQ, AS sum."""
    mates = collections.defaultdict(dict)
    with pysam.AlignmentFile(path, "rb", check_sq=False) as bam:
        for r in bam:
            if r.is_secondary or r.is_supplementary or r.is_unmapped: continue
            mates[r.query_name][1 if r.is_read1 else 2] = r
    rows = []
    for name, d in mates.items():
        if 1 not in d or 2 not in d: continue
        a, b = d[1], d[2]
        assert a.reference_name == b.reference_name and a.is_proper_pair, name
        start = min(a.reference_start, b.reference_start)
        end = max(a.reference_end, b.reference_end)
        rows.append((name, a.reference_name, start, end, min(a.mapping_quality, b.mapping_quality),
                     a.get_tag("AS") + b.get_tag("AS")))
    return pd.DataFrame(rows, columns=["name", "contig", "start", "end", "mapq", "as_nonmouse"])

def read_mouse(path):
    """Mouse pair score per candidate: sum of mate AS; an unaligned mate gets the end-to-end floor minus 1."""
    info = collections.defaultdict(lambda: {1: None, 2: None, "proper": False, "n_aln": 0})
    with pysam.AlignmentFile(path, "rb", check_sq=False) as bam:
        for r in bam:
            if r.is_secondary or r.is_supplementary: continue
            k = 1 if r.is_read1 else 2
            d = info[r.query_name]
            if r.is_unmapped:
                d[k] = min_score(r.query_length) - 1
            else:
                d[k] = r.get_tag("AS"); d["n_aln"] += 1
                d["proper"] = d["proper"] or r.is_proper_pair
    rows = [(n, d[1] + d[2], d["n_aln"], d["proper"]) for n, d in info.items()]
    return pd.DataFrame(rows, columns=["name", "as_mouse", "mouse_mates_aligned", "mouse_proper"])

def gini(x):
    x = np.sort(np.asarray(x, float)); n = len(x)
    if x.sum() == 0: return float("nan")
    return float((2 * np.arange(1, n + 1) - n - 1).dot(x) / (n * x.sum()))

def masked(df):
    m = np.zeros(len(df), bool)
    for _, r in mask.iterrows():
        m |= (df["start"].values < r.end) & (df["end"].values > r.start)
    return m

pairs_all, summary, sp_rows = [], [], []
for lib in libs["library"]:
    nm = read_nonmouse(f"{S}/bam/{lib}.nonmouse.bam")
    mo = read_mouse(f"{S}/bam/{lib}.cand_mm10.bam")
    df = nm.merge(mo, on="name", how="left")
    assert df["as_mouse"].notna().all(), lib
    df["margin"] = df["as_nonmouse"] - df["as_mouse"]
    df["species"] = df["contig"].map(species)
    df["library"] = lib
    df["masked"] = False
    e = df["contig"] == ECOLI
    df.loc[e, "masked"] = masked(df[e])
    pairs_all.append(df)
    c = open(f"{S}/logs/{lib}.counts.tsv").read().split()
    n_trim, n_sub, n_cand = int(c[1]), int(c[2]), int(c[3])
    pc = open(f"{S}/logs/{lib}.pairs.tsv").read().split("\t")
    # mouse denominator from the every-4th-pair subsample
    with pysam.AlignmentFile(f"{S}/bam/{lib}.mouse_sub.bam", "rb", check_sq=False) as bam:
        mq = np.array([r.mapping_quality for r in bam if r.is_read1])
    mouse_rate = len(mq) / n_sub
    row = dict(library=lib, input_pairs=int(pc[1]), name_mismatches=int(pc[4]), trimmed_pairs=n_trim,
               candidate_pairs=n_cand, mouse_sub_pairs=n_sub, mouse_concordant_rate=mouse_rate,
               mouse_mapq30_rate=float((mq >= 30).sum()) / n_sub,
               mouse_pairs_est=mouse_rate * n_trim)
    for sp, g in df.groupby("species"):
        for m in MARGINS:
            sp_rows.append(dict(library=lib, species=sp, margin_min=m, mapq_min=0,
                                pairs=int((g["margin"] >= m).sum())))
        sp_rows.append(dict(library=lib, species=sp, margin_min="mouse_unaligned", mapq_min=0,
                            pairs=int((g["mouse_mates_aligned"] == 0).sum())))
        sp_rows.append(dict(library=lib, species=sp, margin_min=PRIMARY_MARGIN, mapq_min=PRIMARY_MAPQ,
                            pairs=int(((g["margin"] >= PRIMARY_MARGIN) & (g["mapq"] >= PRIMARY_MAPQ)).sum())))
    ec = df[e & (df["margin"] >= PRIMARY_MARGIN) & (df["mapq"] >= PRIMARY_MAPQ)]
    ecu = ec.drop_duplicates(["start", "end"])
    ecm = ec[~ec["masked"]]; ecmu = ecm.drop_duplicates(["start", "end"])
    row.update(ecoli_pairs_all=int(e.sum()), ecoli_pairs=len(ec), ecoli_unique=len(ecu),
               ecoli_pairs_masked=len(ecm), ecoli_unique_masked=len(ecmu),
               ecoli_dup_fraction=1 - len(ecu) / max(len(ec), 1),
               ecoli_frag_median=float((ec["end"] - ec["start"]).median()),
               ecoli_per_million_input=1e6 * len(ec) / int(pc[1]),
               ecoli_pct_of_mouse=100 * len(ec) / row["mouse_pairs_est"])
    summary.append(row)

pairs = pd.concat(pairs_all, ignore_index=True)
summ = pd.DataFrame(summary).merge(libs[["library", "mark", "genotype", "collection_date", "sex"]], on="library")
spec = pd.DataFrame(sp_rows)

# ---- per-Mb rates for every species (primary filter) as a false-positive floor
sizes = {}
for line in open(f"{S}/refs/nonmouse.fa.fai"):
    f = line.split("\t"); sizes[f[0]] = int(f[1])
sp_size = collections.Counter()
for k, v in sizes.items(): sp_size[species(k)] += v
prim = spec[(spec["margin_min"] == PRIMARY_MARGIN) & (spec["mapq_min"] == PRIMARY_MAPQ)].copy()
prim["size_bp"] = prim["species"].map(sp_size)
prim = prim.merge(summ[["library", "input_pairs"]], on="library")
prim["pairs_per_million_input"] = 1e6 * prim["pairs"] / prim["input_pairs"]
prim["pairs_per_Mb_per_million_input"] = prim["pairs_per_million_input"] / (prim["size_bp"] / 1e6)
spec.to_csv(f"{OUT}/species_counts_all_filters.tsv", sep="\t", index=False)
prim.to_csv(f"{OUT}/species_counts_primary.tsv", sep="\t", index=False)

# ---- E. coli coverage in 10 kb bins (unique fragment midpoints, primary filter)
ecp = pairs[(pairs["contig"] == ECOLI) & (pairs["margin"] >= PRIMARY_MARGIN) & (pairs["mapq"] >= PRIMARY_MAPQ)].copy()
ecp_u = ecp.drop_duplicates(["library", "start", "end"]).copy()
nb = math.ceil(ECOLI_LEN / BIN); full = ECOLI_LEN // BIN   # last bin partial, excluded from uniformity stats
ecp_u["bin"] = ((ecp_u["start"] + ecp_u["end"]) // 2) // BIN
mask_bins = set()
for _, r in mask.iterrows(): mask_bins.update(range(r.start // BIN, (r.end - 1) // BIN + 1))
binmat = pd.DataFrame(0, index=range(nb), columns=list(libs["library"]))
for lib, g in ecp_u.groupby("library"):
    binmat[lib] = np.bincount(g["bin"], minlength=nb)[:nb]
binmat.index.name = "bin"
binmat.insert(0, "start", binmat.index * BIN)
binmat.insert(1, "in_mask", [b in mask_bins for b in binmat.index])
binmat.to_csv(f"{OUT}/ecoli_bins_10kb_unique.tsv", sep="\t")
rng = np.random.default_rng(20261219)
unif = []
for lib in libs["library"]:
    for use_mask in (False, True):
        keep = [b for b in range(full) if not (use_mask and b in mask_bins)]
        x = binmat.loc[keep, lib].values
        sims = [gini(rng.multinomial(x.sum(), np.full(len(x), 1 / len(x)))) for _ in range(200)]
        unif.append(dict(library=lib, masked=use_mask, bins=len(x), fragments=int(x.sum()),
                         mean=x.mean(), median=float(np.median(x)), max=int(x.max()),
                         max_over_median=x.max() / max(np.median(x), 0.5), zero_bins=int((x == 0).sum()),
                         gini=gini(x), gini_poisson_expected=float(np.mean(sims)),
                         gini_poisson_sd=float(np.std(sims))))
unif = pd.DataFrame(unif)
# replication gradient: growing E. coli has more DNA near oriC (~3,925,744) than near the terminus (dif ~1,588,800).
# Fit log(bin count + 0.5) on scaled distance from oriC (0 = oriC, 1 = terminus), masked bins excluded.
ORIC = 3_925_744
centers = (np.arange(full) + 0.5) * BIN
d = np.abs(centers - ORIC); d = np.minimum(d, ECOLI_LEN - d) / (ECOLI_LEN / 2)
keep = np.array([b not in mask_bins for b in range(full)])
oriter = {}
for lib in libs["library"]:
    y = np.log(binmat[lib].values[:full][keep] + 0.5)
    slope, icpt, rr, pp, se = stats.linregress(d[keep], y)
    oriter[lib] = (math.exp(-slope), rr)
unif["ori_ter_ratio_fit"] = unif["library"].map(lambda l: oriter[l][0])
unif["ori_ter_r"] = unif["library"].map(lambda l: oriter[l][1])
unif.to_csv(f"{OUT}/ecoli_uniformity.tsv", sep="\t", index=False)

# zero-coverage runs in the pooled data (candidate strain-specific islands)
pooled = binmat[list(libs["library"])].sum(axis=1).values[:full]
runs, cur = [], None
for b, v in enumerate(pooled):
    if v == 0:
        cur = [b, b] if cur is None else [cur[0], b]
    else:
        if cur: runs.append(cur); cur = None
if cur: runs.append(cur)
zr = pd.DataFrame([dict(start=a * BIN, end=(b + 1) * BIN, bins=b - a + 1) for a, b in runs])
zr.to_csv(f"{OUT}/ecoli_zero_runs_pooled.tsv", sep="\t", index=False)

# hotspots: bins far above the pooled median rate
med = np.median(pooled)
hot = []
for b in range(full):
    p = stats.poisson.sf(pooled[b] - 1, max(med, 0.5))
    if pooled[b] >= 5 * max(med, 1) and p < 1e-6:
        hot.append(dict(bin=b, start=b * BIN, pooled=int(pooled[b]), pooled_median=med, in_mask=b in mask_bins))
pd.DataFrame(hot).to_csv(f"{OUT}/ecoli_hotspots.tsv", sep="\t", index=False)

# genotype-linked bins: pooled mutants vs pooled controls, binomial conditional on bin total
mut = [l for l in libs["library"] if "Mut" in l]; ctl = [l for l in libs["library"] if "Ctrl" in l]
bm = binmat[mut].sum(axis=1).values[:full]; bc = binmat[ctl].sum(axis=1).values[:full]
p0 = bm.sum() / (bm.sum() + bc.sum())
gl = []
for b in range(full):
    n = bm[b] + bc[b]
    if n == 0: continue
    p = stats.binomtest(int(bm[b]), int(n), p0).pvalue
    gl.append(dict(bin=b, start=b * BIN, mut=int(bm[b]), ctrl=int(bc[b]),
                   log2_mut_ctrl_vs_global=math.log2(((bm[b] + .5) / (bc[b] + .5)) / (p0 / (1 - p0))),
                   p=p, in_mask=b in mask_bins))
gl = pd.DataFrame(gl)
from statsmodels.stats.multitest import multipletests
gl["q"] = multipletests(gl["p"], method="fdr_bh")[1]
gl.sort_values("p").to_csv(f"{OUT}/ecoli_genotype_bins.tsv", sep="\t", index=False)

# ---- vector elements from the local pass (mates, not pairs)
vec_rows, junc = [], []
for lib in libs["library"]:
    cnt = collections.Counter(); jn = collections.Counter()
    with pysam.AlignmentFile(f"{S}/bam/{lib}.vectors.bam", "rb", check_sq=False) as bam:
        for r in bam:
            if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
            alen = r.query_alignment_length
            cnt[(r.reference_name, "all")] += 1
            if r.mapping_quality >= 10: cnt[(r.reference_name, "mapq10")] += 1
            if alen >= 50: cnt[(r.reference_name, "aligned50")] += 1
            if r.reference_name == "pUC19":
                cig = r.cigartuples
                lc = cig[0][1] if cig[0][0] == 4 else 0; rc = cig[-1][1] if cig[-1][0] == 4 else 0
                if r.reference_start == 237 and lc >= 10: jn["left_237_clip10"] += 1
                if r.reference_end == 309 and rc >= 10: jn["right_309_clip10"] += 1
                if r.reference_start < 309 and r.reference_end > 237: jn["overlap_237_309"] += 1
    for (ref, kind), n in cnt.items():
        vec_rows.append(dict(library=lib, element=ref, filter=kind, mates=n))
    junc.append(dict(library=lib, **{k: jn.get(k, 0) for k in ["left_237_clip10", "right_309_clip10", "overlap_237_309"]}))
vec = pd.DataFrame(vec_rows)
vec.pivot_table(index=["element", "filter"], columns="library", values="mates", fill_value=0).to_csv(f"{OUT}/vector_local_mates.tsv", sep="\t")
pd.DataFrame(junc).to_csv(f"{OUT}/puc19_junction_reads.tsv", sep="\t", index=False)

# ---- preliminary ratios within this collection date (one control/mutant pair per mark)
summ.to_csv(f"{OUT}/library_summary.tsv", sep="\t", index=False)
rat = []
one_pair = all((g.genotype == "ctrl").sum() == 1 and (g.genotype == "mut").sum() == 1 for _, g in summ.groupby("mark")) \
    and {"H2AK119ub", "H3K27ac", "H3K27me3"} <= set(summ["mark"])
if not one_pair:
    print("ratio block skipped: table is not the one-pair-per-mark pilot design (see expansion_stats.py)")
for which, col in ([("raw_pairs", "ecoli_pairs_masked"), ("unique_fragments", "ecoli_unique_masked")] if one_pair else []):
    r = {}
    for mark, g in summ.groupby("mark"):
        c = g[g.genotype == "ctrl"].iloc[0]; m = g[g.genotype == "mut"].iloc[0]
        # mouse / E. coli in each library; ratio mutant over control
        lr = math.log((m.mouse_pairs_est / m[col]) / (c.mouse_pairs_est / c[col]))
        var = 1 / m[col] + 1 / c[col]
        r[mark] = (lr, var)
        rat.append(dict(count=which, contrast=f"{mark} mut/ctrl", log2=lr / math.log(2),
                        ratio=math.exp(lr), lo95=math.exp(lr - 1.96 * var ** .5), hi95=math.exp(lr + 1.96 * var ** .5),
                        ecoli_ctrl=int(c[col]), ecoli_mut=int(m[col])))
    for other in ["H3K27ac", "H3K27me3"]:
        lr = r["H2AK119ub"][0] - r[other][0]; var = r["H2AK119ub"][1] + r[other][1]
        rat.append(dict(count=which, contrast=f"H2AK119ub vs {other} (double ratio)", log2=lr / math.log(2),
                        ratio=math.exp(lr), lo95=math.exp(lr - 1.96 * var ** .5), hi95=math.exp(lr + 1.96 * var ** .5)))
if one_pair: pd.DataFrame(rat).to_csv(f"{OUT}/preliminary_ratios.tsv", sep="\t", index=False)
print(summ.to_string()); print(pd.DataFrame(rat).to_string())
