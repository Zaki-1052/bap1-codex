# research/reviews/opus_audit/code_main/code/bivalent_definition.py
"""composition.py labels bins, not peaks: 'bivalent' = bins inside both an H3K27me3 peak and an active peak,
'me3_only' = H3K27me3-peak bins not inside an active peak. The README describes me3_only as
'control H3K27me3 peak, no control H3K27ac/H3K4me3/ATAC peak' (a peak-level reading).
Quantify how much me3_only territory and adult H2AK119ub control fragments come from H3K27me3 peaks
that do overlap an active peak somewhere (peak-level bivalent), and the date-paired effect for
me3_only bins from peaks without any active overlap (peak-level me3_only)."""
import numpy as np, pandas as pd, pyarrow.parquet as pq
CH = [f"chr{i}" for i in range(1, 20)]; BIN = 50
EPI = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/"
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
lab = {c: z[f"lab_{c}"] for c in CH}
def rd(f):
    b = pd.read_csv(EPI + f, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"]); return b[b.c.isin(CH)]
me3 = rd("K27me3_ctrl.bed"); act = pd.concat([rd("K27ac_ctrl.bed"), rd("K4me3_ctrl.bed"), rd("ATAC_ctrl.bed")])
mixed = {}
for c in CH:
    n = lab[c].size
    a = np.zeros(n + 1, np.int32); d = act[act.c == c]
    np.add.at(a, d.s.to_numpy() // BIN, 1); np.add.at(a, np.minimum((d.e.to_numpy() - 1) // BIN + 1, n), -1)
    am = np.cumsum(a[:-1]) > 0
    cs = np.r_[0, np.cumsum(am)]
    m = np.zeros(n, bool); d = me3[me3.c == c]
    for s, e in zip(d.s.to_numpy() // BIN, np.minimum((d.e.to_numpy() - 1) // BIN + 1, n)):
        if cs[e] - cs[s] > 0:
            m[s:e] = True
    mixed[c] = m & (lab[c] == 6)
terr_me3 = sum(int((lab[c] == 6).sum()) for c in CH); terr_mixed = sum(int(mixed[c].sum()) for c in CH)
print("me3_only territory (Mb)", terr_me3 * BIN / 1e6, "of which in H3K27me3 peaks that overlap an active peak:", terr_mixed * BIN / 1e6, round(terr_mixed / terr_me3, 4))
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
META = META[META.public_name.str.startswith("H2AK119ubLate")]
rows = []
for _, r in META.iterrows():
    t = pq.read_table(f"/data2/codex/work/retained/fragments/{r.run_accession}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    rec = {"name": r.public_name, "date": r.collection_date, "genotype": "mut" if "Mut" in r.public_name else "ctrl", "readable": 0, "me3_only": 0, "me3_mixedpeak": 0, "quiet": 0}
    for ch, s in t.groupby("ch"):
        c = f"chr{int(ch)}"; b = np.minimum((s.left.to_numpy(np.int64) + s.span.to_numpy(np.int64) // 2) // BIN, lab[c].size - 1)
        L = lab[c][b]
        rec["readable"] += int((L < 7).sum()); rec["me3_only"] += int((L == 6).sum()); rec["me3_mixedpeak"] += int(mixed[c][b].sum()); rec["quiet"] += int(((L == 0) | (L == 1)).sum())
    rows.append(rec)
D = pd.DataFrame(rows); D["me3_pure"] = D.me3_only - D.me3_mixedpeak
D.to_csv("results/bivalent_definition_counts.tsv", sep="\t", index=False)
print("control fraction of me3_only fragments in mixed peaks:", round((D[D.genotype == "ctrl"].me3_mixedpeak / D[D.genotype == "ctrl"].me3_only).mean(), 4))
out = []
for d, s in D.groupby("date"):
    f = lambda col: np.log2(s[s.genotype == "mut"][col] / s[s.genotype == "mut"].readable).mean() - np.log2(s[s.genotype == "ctrl"][col] / s[s.genotype == "ctrl"].readable).mean()
    out.append({"date": d, "me3_only_bin_level": f("me3_only"), "me3_only_peak_level": f("me3_pure"), "mixed_part": f("me3_mixedpeak"), "quiet": f("quiet")})
O = pd.DataFrame(out); O.to_csv("results/bivalent_definition_effects.tsv", sep="\t", index=False)
print(O.round(3).to_string(index=False)); print(O.mean(numeric_only=True).round(3).to_dict())
