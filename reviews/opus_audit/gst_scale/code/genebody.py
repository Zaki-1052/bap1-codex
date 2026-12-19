# research/reviews/opus_audit/gst_scale/code/genebody.py
"""Gene-body GST-MeCP2 signal on the lab percentile scale and on depth scales (section 65e premise of section 75).

Genes: run-5 adult gene-body DMR intervals (gencode vM25; same table as mc_dmr in _shared_config.R), deduplicated
by gene keeping the lowest q-value row (dedup_by_gene), autosomes only. Methylation status as in section 65e:
'mC Hyper' / 'mC Hypo' (q<0.05, sign of mod_difference) / 'Not Significant'. Section 75 gene class from the
lab's peak table (MeCP2_annotated.txt; UP / DOWN-only / no significant peak / no peak) by SYMBOL.

Per gene and library:
  pooled  mean 50 bp value of MeCP2Ctrl.bw / MeCP2Mut.bw over the gene body (what section 65e plots;
          = mean of all 8 adult rnorm tracks per genotype, see percentile_scale.py)
  rnorm   mean of the library's percentile track (lab scale)
  norm    mean of the library's RPKM track (bamCoverage depth scale)
  share   fragments (MAPQ>=30, unique, midpoint in body) / library's MAPQ>=30 unique autosomal fragments
Genotype contrasts are log2(mean mut / mean ctrl) per gene within a collection batch (no cross-batch pooling),
then summarized by median across genes and fraction of genes < 0.
Outputs: results/genebody_per_gene.tsv.gz, results/genebody_summary.tsv
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig
sys.path.insert(0, str(Path(__file__).parent))
from frags import load, count_table, AUT

RES = Path(__file__).resolve().parents[1] / "results"
BINS = Path("/data2/codex/work/scratch/opus_audit/gst_scale/bins")
DMR = ("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results/"
       "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818/DMR_mc_control__mutant_20260402_191818.bed")
CH = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
BIN = 50

lib = pd.read_csv(RES / "lib_table.tsv", sep="\t", dtype={"batch": str})
bw = pyBigWig.open(lib.rnorm_bw.iloc[0])
nb = {c: bw.chroms(c) // BIN + 1 for c in CH}
off = np.r_[0, np.cumsum([nb[c] for c in CH])]
OFF = {c: off[i] for i, c in enumerate(CH)}
N = off[-1]

g = pd.read_csv(DMR, sep="\t")
g.columns = ["chr", "start", "end", "num_contexts", "mean_coverage", "mod1", "mod2", "fc", "mod_difference",
             "stat", "p", "q", "annotation", "gene"]
g["chr"] = "chr" + g.chr.astype(str)
g = g.sort_values("q", kind="mergesort").drop_duplicates("gene", keep="first")
g = g[g.chr.isin(AUT)].reset_index(drop=True)
g["meth_status"] = np.where(g.q < 0.05, np.where(g.mod_difference > 0, "mC Hyper", "mC Hypo"), "Not Significant")
print("genes", len(g), g.meth_status.value_counts().to_dict(), flush=True)

pk = pd.read_csv(RES / "peak_windows.tsv.gz", sep="\t")
pk["status"] = np.where(pk.FDR < 0.05, np.where(pk.Fold > 0, "UP", "DOWN"), "NS")
cls = pk.dropna(subset=["SYMBOL"]).groupby("SYMBOL").status.agg(lambda s: "Has UP peak(s)" if (s == "UP").any()
                                                                 else ("Has DOWN peak(s) only" if (s == "DOWN").any()
                                                                       else "No significant peaks"))
g["sec75_class"] = g.gene.map(cls).fillna("No MeCP2 peaks")

a0 = np.array([OFF[c] for c in g.chr]) + g.start.to_numpy(np.int64) // BIN
a1 = np.array([OFF[c] for c in g.chr]) + (g.end.to_numpy(np.int64) - 1) // BIN + 1


def body_means(name):
    x = np.load(BINS / f"{name}.npy", mmap_mode="r")
    cs = np.r_[0.0, np.cumsum(np.asarray(x, dtype=np.float64))]
    return (cs[a1] - cs[a0]) / (a1 - a0)


cols = {}
for name in ("pooled_MeCP2Ctrl", "pooled_MeCP2Mut"):
    cols[name] = body_means(name)
for r in lib[lib.stage == "adult"].itertuples():
    cols[f"{r.track}__rnorm"] = body_means(f"{r.track}__rnorm")
    cols[f"{r.track}__norm"] = body_means(f"{r.track}__norm")
    fr = load(r.h5, minq=30, unique=True)
    cnt = count_table(fr, g.rename(columns={"chr": "chrom"}).assign(a=g.start, b=g.end), how="mid")
    cols[f"{r.track}__share"] = cnt / r.frag_q30u
    print(r.track, flush=True)
V = pd.concat([g[["chr", "start", "end", "gene", "meth_status", "sec75_class", "mod_difference", "q"]],
               pd.DataFrame(cols)], axis=1)
V.to_csv(RES / "genebody_per_gene.tsv.gz", sep="\t", index=False)

rows = []


def summarize(label, batch, ratio, mask_extra=None):
    ok = np.isfinite(ratio)
    for grp_col in ("all", "meth_status", "sec75_class"):
        groups = {"all": ok} if grp_col == "all" else {k: ok & (V[grp_col] == k).to_numpy() for k in V[grp_col].unique()}
        for k, m in groups.items():
            rows.append(dict(scale=label, batch=batch, grouping=grp_col, group=k, n_genes=int(m.sum()),
                             median_log2_mut_over_ctrl=float(np.median(ratio[m])),
                             frac_genes_negative=float((ratio[m] < 0).mean())))


# section 65e reproduction: pooled tracks, ctrl vs mut medians by meth status
for k in ["mC Hyper", "mC Hypo", "Not Significant"]:
    m = V.meth_status == k
    print("65e", k, "n", int(m.sum()), "ctrl median %.4f mut median %.4f" %
          (np.median(V.pooled_MeCP2Ctrl[m]), np.median(V.pooled_MeCP2Mut[m])), flush=True)
with np.errstate(divide="ignore", invalid="ignore"):
    pr = np.log2(V.pooled_MeCP2Mut / V.pooled_MeCP2Ctrl).to_numpy()
pr[~np.isfinite(pr)] = np.nan
summarize("pooled_lab_tracks", "all8v8", pr)
adult = lib[lib.stage == "adult"]
for batch, s in adult.groupby("batch"):
    for kind in ("rnorm", "norm", "share"):
        c = V[[f"{t}__{kind}" for t in s[s.genotype == "ctrl"].track]].mean(axis=1)
        m = V[[f"{t}__{kind}" for t in s[s.genotype == "mut"].track]].mean(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.log2(m / c).to_numpy()
        r[~np.isfinite(r)] = np.nan
        summarize(kind, batch, r)
S = pd.DataFrame(rows)
S.to_csv(RES / "genebody_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(S[S.grouping != "meth_status"].round(4).to_string())
