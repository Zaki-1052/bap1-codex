# extra_diagnostics.py: fragment-length comparison (mouse subsample vs E. coli), the recurring single-locus
# fly hit, and between-library correlation of E. coli 10 kb profiles. Usage: python -I extra_diagnostics.py <scratch> <out>
import sys, numpy as np, pandas as pd, pysam
S, OUT = sys.argv[1:3]
libs = ["H2AK119ubLateCtrl2", "H2AK119ubLateMut2", "H3K27acLateCtrl1", "H3K27acLateMut1", "H3K27me3LateCtrl1", "H3K27me3LateMut1"]
rows = []
for lib in libs:
    with pysam.AlignmentFile(f"{S}/bam/{lib}.mouse_sub.bam", "rb", check_sq=False) as b:
        m = np.array([abs(r.template_length) for r in b if r.is_read1])
    e, fh, fo = [], 0, 0
    with pysam.AlignmentFile(f"{S}/bam/{lib}.nonmouse.bam", "rb", check_sq=False) as b:
        for r in b:
            if not r.is_read1 or r.mapping_quality < 30: continue
            if r.reference_name == "ecoli_MG1655": e.append(abs(r.template_length))
            elif r.reference_name.startswith("fly_"):
                if r.reference_name == "fly_chrX" and 16486000 < r.reference_start < 16488000: fh += 1
                else: fo += 1
    e = np.array(e)
    rows.append(dict(library=lib, mouse_frag_q25=np.percentile(m, 25), mouse_frag_median=np.median(m),
                     mouse_frag_q75=np.percentile(m, 75), ecoli_frag_q25=np.percentile(e, 25),
                     ecoli_frag_median=np.median(e), ecoli_frag_q75=np.percentile(e, 75),
                     fly_chrX_16486k_pairs_mapq30=fh, fly_other_pairs_mapq30=fo))
pd.DataFrame(rows).to_csv(f"{OUT}/extra_diagnostics.tsv", sep="\t", index=False)
b = pd.read_csv(f"{OUT}/ecoli_bins_10kb_unique.tsv", sep="\t")
b = b[(~b["in_mask"]) & (b["start"] < 4_640_000)]
x = np.log((b[libs] + 0.5) / b[libs].sum())
x.corr().round(3).to_csv(f"{OUT}/ecoli_bin_profile_correlation.tsv", sep="\t")
print(pd.DataFrame(rows).to_string())
