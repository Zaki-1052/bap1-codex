# research/reviews/opus_audit/astra_trans/code/dilution.py
"""Library quality vs preference. Valid autosomal trans fraction (raw counts between the
19,606 common bins / all contacts in the library) beside the primary balanced preference,
within-age association, and a bounding calculation: if all extra trans in P13 libraries
(relative to adult) were uniform random ligation with preference 1, what P13 preference
would remain? This is a scenario, not a bound: it fixes adult random-ligation trans at zero and
assumes the true trans fraction is equal at both ages. The same scenario is applied to the
gene-dense panel to show what it would imply there. Exploratory; n = 3 per group."""
import numpy as np, pandas as pd
from scipy import stats
t = pd.read_csv('results/library_quantities.tsv', sep='\t')
raw = t.query("mask=='merged' and kind=='raw' and panel=='enhxenh' and omit=='none'").set_index('library')
bal = t.query("mask=='merged' and kind=='bal' and panel=='enhxenh' and omit=='none'").set_index('library')
gen = t.query("mask=='merged' and kind=='bal' and panel=='genexgene' and omit=='none'").set_index('library')
d = pd.DataFrame({'valid_trans_raw': raw.valid_trans, 'total': raw.total})
d['trans_frac'] = d.valid_trans_raw / d.total
d['pref_enh'] = bal.preference; d['pref_gene'] = gen.preference
d = d.loc[[i for i in d.index if '_ds_' not in i]]
d['age'] = [i.split('_')[0] for i in d.index]; d['geno'] = [i.split('_')[1] for i in d.index]
print(d.round(4).to_string())
print(d.groupby(['age', 'geno'])[['trans_frac', 'pref_enh', 'pref_gene']].mean().round(4).to_string())
for age, g in d.groupby('age'):
    r = stats.spearmanr(g.trans_frac, g.pref_enh)
    x = np.c_[np.ones(6), (g.geno == 'mut').astype(float), g.trans_frac]
    b, *_ = np.linalg.lstsq(x, np.log2(g.pref_enh), rcond=None)
    print(age, 'spearman(trans_frac, pref) rho', round(r.statistic, 3),
          '| OLS log2 pref ~ geno + trans_frac: geno coef', round(b[1], 4), f'({100*(2**b[1]-1):+.2f}%)',
          'trans_frac coef', round(b[2], 3), '(exploratory, 3 df residual)')
# bounding calculation on group means
tf = d.groupby('age').trans_frac.mean(); pe = d.groupby('age').pref_enh.apply(lambda s: 2 ** np.log2(s).mean())
for geno in ['ctrl', 'mut']:
    g = d[d.geno == geno]
    tfp = g[g.age == 'P13'].trans_frac.mean(); tfa = g[g.age == 'adult'].trans_frac.mean()
    pp = 2 ** np.log2(g[g.age == 'P13'].pref_enh).mean(); pa = 2 ** np.log2(g[g.age == 'adult'].pref_enh).mean()
    # extreme assumption: adult has no random-ligation trans; P13 excess trans over adult (per total) is all noise
    # trans contacts T = T_true + N, with T_true/total equal to adult fraction  => eps = 1 - tfa/tfp
    eps = 1 - tfa / tfp
    p_true = 1 + (pp - 1) / (1 - eps)
    print(geno, f'P13 trans frac {tfp:.4f} adult {tfa:.4f}; scenario noise share of P13 trans {eps:.3f}; '
          f'P13 enh pref {pp:.3f} -> scenario {p_true:.3f}; adult {pa:.3f}; '
          f'enh dev change under scenario {100*(pa/p_true-1):+.1f}% (observed {100*(pa/pp-1):+.1f}%)')
    gp = 2 ** np.log2(g[g.age == 'P13'].pref_gene).mean(); ga = 2 ** np.log2(g[g.age == 'adult'].pref_gene).mean()
    g_true = 1 + (gp - 1) / (1 - eps)
    print(geno, f'  gene-dense: P13 {gp:.3f} -> scenario {g_true:.3f}; adult {ga:.3f}; '
          f'gene dev change under scenario {100*(ga/g_true-1):+.1f}% (observed {100*(ga/gp-1):+.1f}%)')
d.to_csv('results/library_quality.tsv', sep='\t', float_format='%.6g')
