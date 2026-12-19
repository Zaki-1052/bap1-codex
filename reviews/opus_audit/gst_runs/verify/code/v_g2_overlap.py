# research/reviews/opus_audit/gst_runs/verify/code/v_g2_overlap.py
"""Independent check of finding G2 (Feb vs Aug adult MeCP2-GST tables).
Reads the two lab DiffBind result files directly (no auditor intermediates).
Counts FDR<0.05 calls by Fold sign, then on autosomes (chr1-19) asks, by >=1 bp
interval overlap (BED half-open as printed; Aug starts are DiffBind-unconverted, so
we also test a 1-bp-padded overlap), how many Feb calls have no Aug region,
and whether any overlapping called pair has opposite sign.
Also decomposes the up:down ratio change.
"""
import sys
import numpy as np, pandas as pd, bioframe as bf

FEB = '/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt'
AUG = '/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt'
AUTO = [f'chr{i}' for i in range(1, 20)]

def load(p, cols=None):
    d = pd.read_csv(p, sep='\t', usecols=['seqnames','start','end','Fold','FDR'])
    d = d.rename(columns={'seqnames':'chrom'})
    d['call'] = np.where(d.FDR < .05, np.sign(d.Fold).astype(int), 0)
    return d

feb, aug = load(FEB), load(AUG)
print('rows feb', len(feb), 'aug', len(aug))
for n, d in [('feb', feb), ('aug', aug)]:
    up, dn = int((d.call==1).sum()), int((d.call==-1).sum())
    print(f'{n} all-chrom calls: up {up} down {dn} total {up+dn} ratio {up/dn:.2f}')
    a = d[d.chrom.isin(AUTO)]
    up, dn = int((a.call==1).sum()), int((a.call==-1).sum())
    print(f'{n} autosomal calls: up {up} down {dn} total {up+dn} ratio {up/dn:.2f}')

fa, aa = feb[feb.chrom.isin(AUTO)].reset_index(drop=True), aug[aug.chrom.isin(AUTO)].reset_index(drop=True)
for pad in [0, 1]:
    aa2 = aa.copy(); aa2['start'] = aa2.start - pad; aa2['end'] = aa2.end + pad
    ov = bf.overlap(fa, aa2, how='left', suffixes=('', '_a'), return_index=True)
    has = ov.groupby('index').index_a.apply(lambda s: s.notna().any())
    fc = fa.call != 0
    print(f'\npad {pad}: Feb autosomal calls with no overlapping Aug region: {int((~has[fc.values]).sum())} / {int(fc.sum())}')
    for s, lab in [(1, 'up'), (-1, 'down')]:
        m = (fa.call == s).values
        print(f'  Feb {lab}: {int(m.sum())}, not tested in Aug: {int((~has[m]).sum())} ({(~has[m]).mean()*100:.1f}%)')
    pairs = ov.dropna(subset=['index_a'])
    both = pairs[(pairs.call != 0) & (pairs.call_a != 0)]
    print(f'  overlapping pairs both called: {len(both)}; opposite sign: {int((both.call != both.call_a).sum())}')
    # Aug region perspective
    ov2 = bf.overlap(aa2, fa, how='left', suffixes=('', '_f'), return_index=True)
    g = ov2.groupby('index')
    anyf = g.index_f.apply(lambda s: s.notna().any())
    fup = g.call_f.apply(lambda s: (s == 1).any()); fdn = g.call_f.apply(lambda s: (s == -1).any())
    ac = aa.call.values
    for s, lab, fs, fo in [(1, 'up', fup, fdn), (-1, 'down', fdn, fup)]:
        m = ac == s
        print(f'  Aug {lab}: {int(m.sum())}; no Feb window {int((~anyf.values[m]).sum())}; Feb same-sign call {int(fs.values[m].sum())}; Feb opposite-sign call {int(fo.values[m].sum())}; tested not called-same {int((anyf.values[m] & ~fs.values[m]).sum())}')
    # ratio decomposition: Feb calls inside vs outside Aug regions
    for inside in [True, False]:
        mm = has.values == inside
        u, d_ = int(((fa.call == 1).values & mm).sum()), int(((fa.call == -1).values & mm).sum())
        print(f'  Feb calls {"inside" if inside else "outside"} Aug regions: up {u} down {d_} ratio {u/max(d_,1):.2f}')
    # Aug calls with/without a same-sign Feb call
    for lab, mm in [('with same-sign Feb call', None)]:
        pass
    m_up = ac == 1; m_dn = ac == -1
    print(f'  Aug up with same-sign Feb: {int((m_up & fup.values).sum())}, without: {int((m_up & ~fup.values).sum())}')
    print(f'  Aug down with same-sign Feb: {int((m_dn & fdn.values).sum())}, without: {int((m_dn & ~fdn.values).sum())}')
