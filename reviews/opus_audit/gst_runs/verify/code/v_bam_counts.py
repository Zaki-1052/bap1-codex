# research/reviews/opus_audit/gst_runs/verify/code/v_bam_counts.py
"""(a) Which BAM version / counting rule reproduces the exported counts of S48mut1?
(b) Which 260404 BAM is adult_ctrl6 / adult_mut6 in the age tables?
Raw exported counts = normalized / factor (factor = smallest positive normalized value per column;
integrality checked). Regions: 400 random autosomal rows with exported raw count >= 3 in the column
of interest (seed 7). For each region and BAM, count with pysam under rules:
  pairs_proper : distinct query names of reads with flag proper-pair, mapped, primary, overlapping region
  names_mapped : distinct query names of any mapped primary read overlapping region (pairs + singletons)
  reads_mapped : number of mapped primary reads overlapping (each mate counted)
Region coordinates are used as exported (start treated as 1-based inclusive, i.e. pysam fetch start-1..end),
and also +-1 bp; the summary is the fraction of regions with exact equality and the SD of log2 ratio.
"""
import sys, numpy as np, pandas as pd, pysam

B = '/data2/rs_256/workdir/aligned.aug10/sorted/'
DPA = '/data2/rs_256/workdir/DPA/MeCP2'
AUTO = {f'chr{i}' for i in range(1, 20)}
rng = np.random.default_rng(7)

def raw_of(n, col):
    v = n[col].values; f = v[v > 0].min(); r = v / f
    assert np.abs(r - np.round(r)).max() < 1e-6, col
    return np.round(r).astype(int)

def count(bam, chrom, s, e):
    pp, nm, rd = set(), set(), 0
    for a in bam.fetch(chrom, max(0, s - 1), e):
        if a.is_unmapped or a.is_secondary or a.is_supplementary:
            continue
        rd += 1; nm.add(a.query_name)
        if a.is_proper_pair:
            pp.add(a.query_name)
    return len(pp), len(nm), rd

def test(table_csv, col, bams, label, n=400):
    t = pd.read_csv(table_csv, index_col=0)
    raw = raw_of(t, col)
    ok = np.where(t.seqnames.isin(AUTO).values & (raw >= 3))[0]
    pick = rng.choice(ok, size=min(n, len(ok)), replace=False)
    out = []
    for bname in bams:
        bam = pysam.AlignmentFile(B + bname)
        for i in pick:
            ch, s, e = t.seqnames.iat[i], int(t.start.iat[i]), int(t.end.iat[i])
            pp, nm, rd = count(bam, ch, s, e)
            out.append(dict(label=label, column=col, bam=bname.split('_GST')[0], region=f'{ch}:{s}-{e}', exported=int(raw[i]),
                            pairs_proper=pp, names_mapped=nm, reads_mapped=rd))
        bam.close()
    d = pd.DataFrame(out)
    for bname, g in d.groupby('bam', sort=False):
        msg = []
        for rule in ['pairs_proper', 'names_mapped', 'reads_mapped']:
            eq = (g[rule] == g.exported).mean()
            lrat = np.log2((g[rule] + 0.5) / (g.exported + 0.5))
            msg.append(f'{rule}: exact {eq:.3f} median diff {np.median(g[rule]-g.exported):+.1f} SD log2 {lrat.std():.3f}')
        print(f'[{label}] {col} vs {bname}: ' + ' | '.join(msg))
    return d

if __name__ == '__main__':
    res = []
    aug = f'{DPA}/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_normalized_counts.csv'
    b42 = '250724_index_42_Bap1_Math1_P90_mut1_GST-MeCP2_S48_L007_aligned_reads.bam'
    b44 = '250724_index_44_Bap1_Math1_P90_mut2_GST-MeCP2_S50_L007_aligned_reads.bam'
    res.append(test(aug, 'S50mut2', [b44], 'aug_calibration'))
    res.append(test(aug, 'S48mut1', [b42], 'aug_S48'))
    mut_age = f'{DPA}/MeCP2_mut_adultvsyoung/MeCP2_mut_adultvsyoung_normalized_counts.csv'
    ctrl_age = f'{DPA}/MeCP2_ctrl_adultvsyoung/MeCP2_ctrl_adultvsyoung_normalized_counts.csv'
    res.append(test(mut_age, 'P90_mut1', [b42], 'age_S48', n=300))
    c404 = [f'260404_index_{i}_Bap1_Math1_{a}_GST-MeCP2_S{s}_L002_aligned_reads.bam' for i, a, s in
            [(17, 'P12_ctrl1', 12), (19, 'P12_ctrl2', 14), (21, 'adult_ctrl1', 16), (18, 'P12_mut1', 13), (20, 'P12_mut2', 15), (22, 'adult_mut1', 17)]]
    res.append(test(ctrl_age, 'adult_ctrl6', c404, 'map_ctrl6', n=150))
    res.append(test(mut_age, 'adult_mut6', c404, 'map_mut6', n=150))
    pd.concat(res).to_csv('/data2/codex/research/reviews/opus_audit/gst_runs/verify/results/v_bam_counts.tsv.gz', sep='\t', index=False)
