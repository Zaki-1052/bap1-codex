# research/reviews/opus_audit/meth_result4/verify/code/v5_island_tss_counts.py
# Independent rebuild, directly from the per-CpG adult count export (Tabix) and
# the mm10 FASTA, of per-pool counts for every autosomal annotated CpG island and
# TSS region. Applies modality's depth rule as the auditor describes it (CpG used
# if mean num_total over the 8 pools >= 10; absent rows count 0) and checks:
#  - tested status in the archived BED <=> >=1 CpG passing,
#  - site count vs BED num_contexts,
#  - reference CpGs per feature and the fraction used.
# Quant file 'Start' is the 1-based position of the C (verified against FASTA:
# fetch(chr1, 3000826, 3000828) == 'CG'), so pos0 = Start - 1; a feature
# [Start, End) contains the CpG if Start <= pos0 < End.
import sys, datetime, glob
import numpy as np, pandas as pd, pysam

print("start", datetime.datetime.utcnow().isoformat(), "UTC", " ".join(sys.argv))
BASE = "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality"
RES = f"{BASE}/outputs/run-5/outputs_CG/Results"
QUANT = "/data2/codex/repos/quant_CG_adult"
OUT = "/data2/codex/research/reviews/opus_audit/meth_result4/verify/results"
SCR = "/data2/codex/work/scratch/opus_audit/meth_result4_verify"
meta = pd.read_csv(f"{BASE}/metadata.tsv", sep="\t")
samples = meta.sample_id.tolist()
tbx = {s: pysam.TabixFile(f"{QUANT}/{s}.genome.modc_quant.tsv.gz") for s in samples}
fa = pysam.FastaFile("/data2/codex/work/reference_data/mm10.fa")
AUTO = [str(i) for i in range(1, 20)]
CTX = {"islands": ("cpg_islands", "gencode.vM25.mouse.cpg_islands.annotation/DMR_20260402_191006"),
       "tss": ("tss_region", "gencode.vM25.mouse.tss_region.annotation/DMR_20260402_192302")}

summary = []
for ctx, (annname, dmrdir) in CTX.items():
    ann = pd.read_csv(f"{BASE}/mm10/gencode.vM25.mouse.{annname}.annotation.bed.gz", sep="\t", dtype={"Chromosome": str})
    ann = ann[ann.Chromosome.isin(AUTO)].drop_duplicates(["Chromosome", "Start", "End"]).reset_index(drop=True)
    bed = pd.read_csv(glob.glob(f"{RES}/{dmrdir}/DMR_mc_control__mutant_*.bed")[0], sep="\t", dtype={"Chromosome": str})
    bed = bed[bed.Chromosome.isin(AUTO)].drop_duplicates(["Chromosome", "Start", "End"])
    bed_n = {(r.Chromosome, r.Start, r.End): r.num_contexts for r in bed.itertuples()}
    recs = []
    for k, r in enumerate(ann.itertuples()):
        ch, st, en = r.Chromosome, int(r.Start), int(r.End)
        seq = fa.fetch("chr" + ch, st, en + 1).upper()  # +1 so a C at End-1 followed by G is seen
        ref_cpg = sum(1 for i in range(en - st) if seq[i:i + 2] == "CG")
        depth = {}
        mc = {}; hmc = {}
        for j, s in enumerate(samples):
            # tabix region is 1-based inclusive on the Start column: pos0 in [st, en) <=> Start in [st+1, en]
            for line in tbx[s].fetch(ch, max(st - 1, 0), en + 1):
                f = line.split("\t")
                p = int(f[1])
                if not (st + 1 <= p <= en):
                    continue
                if p not in depth:
                    depth[p] = np.zeros(8); mc[p] = np.zeros(8); hmc[p] = np.zeros(8)
                depth[p][j] = int(f[6]); mc[p][j] = int(f[3]); hmc[p][j] = int(f[4])
        pos = sorted(depth)
        D = np.array([depth[p] for p in pos]) if pos else np.zeros((0, 8))
        M = np.array([mc[p] for p in pos]) if pos else np.zeros((0, 8))
        H = np.array([hmc[p] for p in pos]) if pos else np.zeros((0, 8))
        keep = D.mean(1) >= 10 if len(pos) else np.zeros(0, bool)
        rec = dict(chrom=ch, start=st, end=en, ref_cpg=ref_cpg, observed_cpg=len(pos),
                   pass_cpg=int(keep.sum()), median_mean_depth_all=float(np.median(D.mean(1))) if len(pos) else 0.0,
                   tested=(ch, st, en) in bed_n, bed_num_contexts=bed_n.get((ch, st, en), np.nan))
        for j, s in enumerate(samples):
            rec[f"tot_{j}"] = D[keep, j].sum(); rec[f"mc_{j}"] = M[keep, j].sum(); rec[f"hmc_{j}"] = H[keep, j].sum()
        recs.append(rec)
        if k % 5000 == 0:
            print(ctx, k, datetime.datetime.utcnow().isoformat(), flush=True)
    df = pd.DataFrame(recs)
    df.to_csv(f"{SCR}/{ctx}_counts.tsv.gz", sep="\t", index=False)
    t = df.tested
    s = dict(context=ctx, annotated_auto_unique=len(df), tested=int(t.sum()), untested=int((~t).sum()),
             untested_pct=round(100 * (~t).mean(), 1),
             tested_but_no_passing_cpg=int((t & (df.pass_cpg == 0)).sum()),
             untested_with_passing_cpg=int((~t & (df.pass_cpg > 0)).sum()),
             site_count_match_pct=round(100 * (df.loc[t, "pass_cpg"] == df.loc[t, "bed_num_contexts"]).mean(), 2),
             ref_cpg_tested=int(df.loc[t, "ref_cpg"].sum()), used_cpg_tested=int(df.loc[t, "pass_cpg"].sum()),
             used_pct=round(100 * df.loc[t, "pass_cpg"].sum() / df.loc[t, "ref_cpg"].sum(), 1),
             median_ref_cpg_tested=float(df.loc[t, "ref_cpg"].median()),
             median_used_cpg_tested=float(df.loc[t, "pass_cpg"].median()),
             median_depth_untested=float(df.loc[~t, "median_mean_depth_all"].median()))
    summary.append(s)
    print(s, flush=True)
pd.DataFrame(summary).to_csv(f"{OUT}/v5_island_tss_testability.tsv", sep="\t", index=False)
print("end", datetime.datetime.utcnow().isoformat(), "UTC")
