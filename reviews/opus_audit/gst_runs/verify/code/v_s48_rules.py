# research/reviews/opus_audit/gst_runs/verify/code/v_s48_rules.py
"""Extra counting rules for S48mut1 (index_42, unfiltered on disk) vs exported Aug and age counts,
calibrated on S50mut2 (index_44, proper-pair filtered). Rules (distinct query names of primary mapped reads
overlapping the region):
  proper        flag 0x2
  both_mapped   mate mapped (0x8 unset), any pairing
  both_same_chr mate mapped on same chromosome
  mapq_any_ge1  'both_same_chr' with MAPQ>=1 on the overlapping read
  fragment      both mates mapped same chr, fragment span [min start, max end] (using TLEN) overlaps region;
                counted from reads fetched in region +-1 kb
Also reports exported library-size factor implied by DiffBind (factor * libsize constant across columns).
"""
import numpy as np, pandas as pd, pysam
B = '/data2/rs_256/workdir/aligned.aug10/sorted/'
DPA = '/data2/rs_256/workdir/DPA/MeCP2'
AUTO = {f'chr{i}' for i in range(1, 20)}
rng = np.random.default_rng(11)

def raw_of(n, col):
    v = n[col].values; f = v[v > 0].min(); r = v / f
    assert np.abs(r - np.round(r)).max() < 1e-6
    return np.round(r).astype(int), f

def rules(bam, ch, s, e):
    R = {k: set() for k in ['proper', 'both_mapped', 'both_same_chr', 'mapq_ge1', 'fragment']}
    for a in bam.fetch(ch, max(0, s - 1001), e + 1000):
        if a.is_unmapped or a.is_secondary or a.is_supplementary:
            continue
        ov = a.reference_end > s - 1 and a.reference_start < e
        q = a.query_name
        if ov:
            if a.is_proper_pair: R['proper'].add(q)
            if not a.mate_is_unmapped:
                R['both_mapped'].add(q)
                if a.next_reference_id == a.reference_id:
                    R['both_same_chr'].add(q)
                    if a.mapping_quality >= 1: R['mapq_ge1'].add(q)
        if (not a.mate_is_unmapped) and a.next_reference_id == a.reference_id and a.template_length != 0:
            fs = min(a.reference_start, a.next_reference_start); fe = fs + abs(a.template_length)
            if fe > s - 1 and fs < e:
                R['fragment'].add(q)
    return {k: len(v) for k, v in R.items()}

def run(table, col, bname, label, n=300):
    t = pd.read_csv(table, index_col=0); raw, f = raw_of(t, col)
    ok = np.where(t.seqnames.isin(AUTO).values & (raw >= 3))[0]
    pick = rng.choice(ok, size=n, replace=False)
    bam = pysam.AlignmentFile(B + bname); out = []
    for i in pick:
        r = rules(bam, t.seqnames.iat[i], int(t.start.iat[i]), int(t.end.iat[i])); r['exported'] = int(raw[i]); out.append(r)
    d = pd.DataFrame(out)
    print(f'[{label}] {col} factor {f:.6f}')
    for k in ['proper', 'both_mapped', 'both_same_chr', 'mapq_ge1', 'fragment']:
        print(f'   {k:14s} exact {(d[k]==d.exported).mean():.3f}  within1 {((d[k]-d.exported).abs()<=1).mean():.3f}  median diff {np.median(d[k]-d.exported):+.1f}  sum ratio {d[k].sum()/d.exported.sum():.3f}')
    return d

aug = f'{DPA}/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_normalized_counts.csv'
age = f'{DPA}/MeCP2_mut_adultvsyoung/MeCP2_mut_adultvsyoung_normalized_counts.csv'
b42 = '250724_index_42_Bap1_Math1_P90_mut1_GST-MeCP2_S48_L007_aligned_reads.bam'
b44 = '250724_index_44_Bap1_Math1_P90_mut2_GST-MeCP2_S50_L007_aligned_reads.bam'
run(aug, 'S50mut2', b44, 'aug calib S50')
run(aug, 'S48mut1', b42, 'aug S48')
run(age, 'P90_mut2', b44, 'age calib S50')
run(age, 'P90_mut1', b42, 'age S48')
# implied library sizes: DiffBind normalized = raw * (mean libsize / libsize) -> factor*libsize constant
t = pd.read_csv(aug, index_col=0)
print('Aug implied factors (smallest positive normalized value):')
for c in t.columns[5:]:
    v = t[c].values; print(f'   {c}: {v[v>0].min():.6f}')
