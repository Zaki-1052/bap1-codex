# research/reviews/opus_audit/astra_unreviewed/code/local_rna_L2.py
"""L2 checks for local_rna's 541 far-from-gene dual-mark gain tiles.
(1) RNA: in 30 zero-4kb tiles and 30 tiles with RNA, count qualifying fragments directly from the
    14 original STAR BAMs with pysam (primary, paired, mate on same chromosome, MAPQ>=30, NH==1,
    >=1 aligned reference base inside the region; query names counted once), in the central
    500 bp tile and in the +/-2 kb (4 kb) neighbourhood.
(2) DNA: recompute total modified CG means per tile from integer evoC counts (plus C, common in
    all 16 pools) and form: (a) held-out batch-2 effect (the study's total_adult11);
    (b) batch-1 effect (the pools whose controls selected gain11); (c) all four adult pairs;
    and the selection quantity (adult batch-1 controls minus P12 suffix-1 controls).
"""
import json, numpy as np, pandas as pd, pysam
R = "/data2/codex/research/investigations"; W = "/data2/codex/work/retained"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/results"
tiles = pd.read_csv(f"{OUT}/local_rna_541_tiles.tsv", sep="\t")
bams = json.load(open(f"{R}/local_rna/results/tile_bam_inputs.json"))
rng = np.random.default_rng(20261219)
z = tiles[tiles.zero_4kb].sample(30, random_state=1)
nz = tiles[~tiles.zero_core].sample(30, random_state=2)
check = pd.concat([z.assign(kind="zero_4kb"), nz.assign(kind="nonzero_core")])

def count(bam, chrom, lo, hi):
    names = set()
    for r in bam.fetch(chrom, lo, hi):
        if r.is_secondary or r.is_supplementary or r.is_qcfail or r.is_unmapped:
            continue
        if not r.is_paired or r.mate_is_unmapped or r.next_reference_id != r.reference_id:
            continue
        if r.mapping_quality < 30 or (r.has_tag("NH") and r.get_tag("NH") != 1):
            continue
        if any(s < hi and e > lo for s, e in r.get_blocks()):
            names.add(r.query_name)
    return len(names)

rows = []
for e in bams:
    bam = pysam.AlignmentFile(e["bam"])
    for t in check.itertuples():
        c = (t.start + t.end) // 2
        rows.append(dict(sample=e["sample"], row=t.row, kind=t.kind, core=count(bam, t.chrom, t.start, t.end),
                         nb4kb=count(bam, t.chrom, c - 2000, c + 2000)))
rna = pd.DataFrame(rows)
rna.to_csv(f"{OUT}/local_rna_L2_bam.tsv", sep="\t", index=False)
agg = rna.groupby(["row", "kind"])[["core", "nb4kb"]].sum().reset_index()
print("zero_4kb tiles with any BAM fragment in 4 kb:", int((agg[agg.kind == "zero_4kb"].nb4kb > 0).sum()), "/ 30")
print("nonzero tiles with zero BAM core fragments:", int((agg[agg.kind == "nonzero_core"].core == 0).sum()), "/ 30")
# compare with archived arrays
arr = {e["sample"]: np.load(f"{R}/local_rna/results/tile_arrays/{e['sample']}.npz")["n"].sum(axis=1) for e in bams}
rna["archived_core"] = [arr[s][r] for s, r in zip(rna["sample"], rna["row"])]
print("core counts equal to archived arrays:", (rna.core == rna.archived_core).mean())

# DNA from integer counts
LIB = pd.read_csv(f"{R}/acquisition/results/libraries.tsv", sep="\t")
order = list(LIB.sort_values("offset").sample_id)
out = []
for chrom, g in tiles.groupby("chrom"):
    pos = np.load(f"{W}/cg/{chrom}.npz")["pos"]
    raw = {}
    for st in ("adult", "P12"):
        zz = np.load(f"{W}/quant/{st}/{chrom}.npz")
        for i, s in enumerate(zz["sample_id"]):
            raw[s] = zz["raw"][:, i, :]
    A = np.stack([raw[s] for s in order], axis=1)
    den = A[:, :, 2] + A[:, :, 3]
    common = (den > 0).all(axis=1)
    for t in g.itertuples():
        idx = np.where((pos >= t.start) & (pos < t.end) & common)[0]
        T = (100 * A[idx, :, 2] / den[idx]).mean(0) if len(idx) else np.full(16, np.nan)
        out.append(dict(row=t.row, chrom=chrom, n_dyads=len(idx), study_total_adult11=t.total_adult11, zero_core=t.zero_core,
                        zero_4kb=t.zero_4kb,
                        heldout_b2=np.mean([T[13] - T[9], T[15] - T[11]]),
                        selection_b1=np.mean([T[12] - T[8], T[14] - T[10]]),
                        all_adult=np.mean([T[13] - T[9], T[15] - T[11], T[12] - T[8], T[14] - T[10]]),
                        screen_change=np.mean([T[8], T[10]]) - np.mean([T[0], T[2]]),
                        P12_effect=np.mean([T[4] - T[0], T[6] - T[2], T[5] - T[1], T[7] - T[3]])))
dna = pd.DataFrame(out)
dna.to_csv(f"{OUT}/local_rna_L2_dna.tsv", sep="\t", index=False)
print("max |heldout_b2 - study total_adult11|:", np.nanmax(np.abs(dna.heldout_b2 - dna.study_total_adult11)))
print("screen change >= 20 in all tiles:", (dna.screen_change >= 20).mean())
summ = dna.groupby("zero_4kb")[["heldout_b2", "selection_b1", "all_adult", "P12_effect"]].mean()
summ.loc["all_541"] = dna[["heldout_b2", "selection_b1", "all_adult", "P12_effect"]].mean()
print(summ.round(3))
summ.to_csv(f"{OUT}/local_rna_L2_dna_summary.tsv", sep="\t")
