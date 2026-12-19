# research/reviews/opus_audit/gst_runs/verify/code/v_libsize_product.py
"""Is DiffBind's normalization factor x (samtools idxstats mapped reads) constant across columns?
Factor = smallest positive normalized value divided by k (k = 1, 2, 3: first k giving integral raw counts;
the Aug count filter can remove every raw=1 cell of a column). Compares S48mut1's product under three
candidate library sizes: mapped (15,788,575), properly paired (13,876,378), all records (37,005,780)."""
import numpy as np, pandas as pd, re
DPA = '/data2/rs_256/workdir/DPA/MeCP2'
lib = {}
for line in open('/data2/codex/research/reviews/opus_audit/gst_runs/verify/logs/v_libsize.log'):
    if line.startswith('#'): continue
    n, m, u = line.split('\t'); lib[n] = int(m)
FIX = dict(P90ctrl1='250724_index_41', P90ctrl2='250724_index_43', P90_mut1='250724_index_42', P90_mut2='250724_index_44',
           adult_ctrl6='260404_index_21', adult_mut6='260404_index_22', P12_ctrl1='260404_index_17', P12_ctrl2='260404_index_19',
           P12_mut1='260404_index_18', P12_mut2='260404_index_20', S47ctrl1='250724_index_41', S48mut1='250724_index_42',
           S49ctrl2='250724_index_43', S50mut2='250724_index_44')
def bam_for(col):
    if col in FIX: idx = FIX[col]
    elif (m := re.fullmatch(r'S(\d+)(ctrl|mut)\d', col)): idx = f'250917_index_{m.group(1)}'
    elif (m := re.fullmatch(r'adult_(ctrl|mut)(\d)', col)): i = int(m.group(2)); idx = f'250917_index_{2*i-1 if m.group(1)=="ctrl" else 2*i}'
    elif (m := re.fullmatch(r'P13_(ctrl|mut)(\d)', col)): i = int(m.group(2)); idx = f'260226_index_{25+2*i if m.group(1)=="ctrl" else 26+2*i}'
    else: raise ValueError(col)
    return [k for k in lib if k.startswith(idx + '_')][0]
def factor(v):
    f0 = v[v > 0].min()
    for k in (1, 2, 3):
        r = v / (f0 / k)
        if np.abs(r - np.round(r)).max() < 1e-6: return f0 / k, k
    raise ValueError('no integral factor')
for table, path in [('aug', f'{DPA}/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_normalized_counts.csv'),
                    ('ctrl', f'{DPA}/MeCP2_ctrl_adultvsyoung/MeCP2_ctrl_adultvsyoung_normalized_counts.csv'),
                    ('mut', f'{DPA}/MeCP2_mut_adultvsyoung/MeCP2_mut_adultvsyoung_normalized_counts.csv')]:
    t = pd.read_csv(path, index_col=0)
    prods = {}
    for c in t.columns[5:]:
        f, k = factor(t[c].values); b = bam_for(c); prods[c] = (b, f * lib[b], k, f)
    p = np.array([x[1] for c, x in prods.items() if c not in ('S48mut1', 'P90_mut1')])
    print(f'{table}: factor*mapped over other columns: mean {p.mean():.0f} CV {p.std()/p.mean()*100:.3f}% range {p.min():.0f}..{p.max():.0f}')
    for c, (b, x, k, f) in prods.items(): print(f'   {c:12s} {b:40s} k={k} factor {f:.6f} product {x:.0f} ({(x/p.mean()-1)*100:+.2f}%)')
    s48 = 'S48mut1' if table == 'aug' else ('P90_mut1' if table == 'mut' else None)
    if s48:
        f = prods[s48][3]
        for name, L in [('mapped', 15788575), ('proper', 13876378), ('all_records', 37005780)]:
            print(f'   S48 product with {name} {L}: {f*L:.0f} ({(f*L/p.mean()-1)*100:+.2f}% vs others mean)')
