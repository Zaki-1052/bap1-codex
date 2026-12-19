# research/reviews/opus_audit/offset_marks/code/numbering_check.py
"""Does plotted track H3K27me3{ctrl,mut}N correspond to public library H3K27me3Late{Ctrl,Mut}N?

The date pairing of adult H3K27me3 offsets assumes it (as Opus did). Astra verified the numbering for
adult H3K27ac and ATAC (investigations/fragments/results/residual_mapping.tsv) and Opus for H2AK119ub
(lab_trace chr19_mapping.tsv); H3K27me3 was not checked.
Method: one autosome (argv[2], default chr19), 5 kb bins. Tracks: mean signal per bin. Fragments (MAPQ>=30, deduplicated on ch/left/span):
midpoint counts per bin. log1p, then each bin centred across the 8 libraries (removes the shared profile),
then Pearson r between every track and every fragment library."""
import sys
import numpy as np, pandas as pd, pyarrow.parquet as pq, pyBigWig

W = 5000
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
FR = {"SRR37101551": "/data2/codex/work/retained/polycomb/fragments/SRR37101551.parquet"}
for s in ["SRR37101543", "SRR37101544", "SRR37101545", "SRR37101546", "SRR37101547", "SRR37101548", "SRR37101550"]:
    FR[s] = f"/data2/codex/work/retained/opus/fragments_me3_adult/{s}.parquet"
meta = pd.read_csv(META, sep="\t", dtype=str).set_index("run_accession")
CHROM = sys.argv[2] if len(sys.argv) > 2 else "chr19"
L = pyBigWig.open("/data/rs_256/genomewide_plots/H3K27me3ctrl1.bw").chroms(CHROM); n = L // W + 1
tracks = {f"H3K27me3{g}{i}": f"/data/rs_256/genomewide_plots/H3K27me3{g}{i}.bw" for g in ("ctrl", "mut") for i in range(1, 5)}
T = {}
for k, p in tracks.items():
    bw = pyBigWig.open(p)
    v = np.array(bw.stats(CHROM, 0, L, type="mean", nBins=n), dtype=float)
    T[k] = np.log1p(np.nan_to_num(v))
F = {}
for srr, p in FR.items():
    t = pq.read_table(p, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[(t.ch == int(CHROM[3:])) & (t.mapq >= 30)].drop_duplicates(["ch", "left", "span"])
    mid = (t.left.astype(np.int64) + t.span.astype(np.int64) // 2) // W
    F[meta.loc[srr, "public_name"]] = np.log1p(np.bincount(mid, minlength=n)[:n].astype(float))
Tm = pd.DataFrame(T); Fm = pd.DataFrame(F)
# argv[3] == "genotype": centre each bin within genotype (4 libraries each) so the genotype block does not
# dominate; tracks are then compared only with fragment libraries of the same genotype.
if len(sys.argv) > 3 and sys.argv[3] == "genotype":
    rows = []
    for gt, gp in (("ctrl", "Ctrl"), ("mut", "Mut")):
        tc = Tm[[k for k in Tm if f"me3{gt}" in k]]; fc = Fm[[k for k in Fm if f"Late{gp}" in k]]
        tc = tc.sub(tc.mean(axis=1), axis=0); fc = fc.sub(fc.mean(axis=1), axis=0)
        rows.append(pd.DataFrame({f: [np.corrcoef(tc[t], fc[f])[0, 1] for t in tc] for f in fc}, index=tc.columns))
    C = pd.concat(rows).fillna(-9)
else:
    Tc = Tm.sub(Tm.mean(axis=1), axis=0); Fc = Fm.sub(Fm.mean(axis=1), axis=0)
    C = pd.DataFrame({f: [np.corrcoef(Tc[t], Fc[f])[0, 1] for t in Tc] for f in Fc}, index=Tc.columns)
C = C[sorted(C.columns)]
print(C.round(3).to_string())
best = C.idxmax(axis=1)
out = pd.DataFrame({"track": C.index, "best_public": best.values, "r_best": C.max(axis=1).values,
                    "r_second": [np.sort(C.loc[t].values)[-2] for t in C.index],
                    "expected_public": [t.replace("H3K27me3ctrl", "H3K27me3LateCtrl").replace("H3K27me3mut", "H3K27me3LateMut") for t in C.index]})
out["matches"] = out.best_public == out.expected_public
out.to_csv(sys.argv[1], sep="\t", index=False)
print(out.to_string(index=False))
