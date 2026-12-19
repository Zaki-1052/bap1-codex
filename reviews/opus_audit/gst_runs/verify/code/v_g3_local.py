# research/reviews/opus_audit/gst_runs/verify/code/v_g3_local.py
"""Independent check of finding G3 (local GST gain vs joint DNA call, Feb vs Aug).
Gene universe: Astra's 15,348 eligible genes (reviews/final/eligibility_analyzed.tsv.gz) joined on
gene/chrom/start/end to reviews/final/coordinates/gene_equivalence.tsv.gz for restored exclusive ends,
new_joint (edgeR 5mCG gain & 5hmCG loss), mc_delta, hmc_delta.
Peaks: autosomal, not overlapping the Cre or merged artifact blacklists (peak start-1, as Astra).
Rule 'assigned': peak SYMBOL == gene and peak overlaps gene interval (Astra's local rule; Aug SYMBOL from
the auditor's ChIPseeker annotation, the only annotation of the Aug table).
Rule 'overlap': any peak overlapping the gene interval, annotation ignored (my alternative estimand).
Universe per rule/table: genes with >=1 qualifying peak; gain: >=1 qualifying peak with FDR<.05, Fold>0.
Woolf 95% interval (independent genes assumed; Astra used chromosome deletion).
"""
import numpy as np, pandas as pd, bioframe as bf
R = '/data2/codex/research/reviews/final'
M = '/data2/codex/repos/mariner_hi-c'
AUTO = [f'chr{i}' for i in range(1, 20)]
a = pd.read_csv(f'{R}/eligibility_analyzed.tsv.gz', sep='\t', usecols=['gene', 'chrom', 'start', 'end'])
b = pd.read_csv(f'{R}/coordinates/gene_equivalence.tsv.gz', sep='\t').rename(columns={'name': 'gene'})
z = a.merge(b[['gene', 'chrom', 'start', 'end', 'exclusive_end', 'new_joint', 'mc_delta', 'hmc_delta']], on=['gene', 'chrom', 'start', 'end'], validate='1:1')
assert len(z) == len(a) == 15348 and z.gene.is_unique
z['end'] = z.exclusive_end
z = z[z.chrom.isin(AUTO)].reset_index(drop=True)
bl = pd.concat([pd.read_csv(p, sep='\t', header=None, usecols=[0, 1, 2], names=['chrom', 'start', 'end']) for p in
                [f'{M}/tads/cre_artifact_blacklist.bed', f'{M}/abc/reference/mm10_merged_blacklist.bed']])

def peaks(path):
    p = pd.read_csv(path, sep='\t', low_memory=False, usecols=['seqnames', 'start', 'end', 'Fold', 'FDR', 'SYMBOL']).rename(columns={'seqnames': 'chrom'})
    p = p[p.chrom.isin(AUTO)].reset_index(drop=True)
    q = p.assign(start=p.start - 1)
    hit = bf.overlap(q, bl, how='inner', return_index=True, suffixes=('', '_b'))['index'].unique()
    keep = np.ones(len(p), bool); keep[hit] = False
    p = p[keep].reset_index(drop=True); p['gain'] = (p.FDR < .05) & (p.Fold > 0)
    return p

def labels(p, rule):
    ov = bf.overlap(z[['chrom', 'start', 'end', 'gene']], p[['chrom', 'start', 'end', 'SYMBOL', 'gain']], how='inner', suffixes=('', '_p'))
    # Astra's test is peak.start <= gene_end_excl & peak.end > gene.start (closed on the left end); bioframe is half-open.
    # Add peaks touching exactly at peak.start == gene end_excl.
    if rule == 'assigned':
        ov = ov[ov.SYMBOL_p == ov.gene]
    g = ov.groupby('gene').gain_p.any()
    return g

def summarize(name, g, universe=None):
    d = z.set_index('gene').loc[g.index].assign(gain=g.values)
    if universe is not None:
        d = d[d.index.isin(universe)]
    A = int((d.gain & d.new_joint).sum()); N = int(d.gain.sum()); B = int((~d.gain & d.new_joint).sum()); Mm = int((~d.gain).sum())
    lor = np.log(A / (N - A)) - np.log(B / (Mm - B)); se = np.sqrt(1 / A + 1 / (N - A) + 1 / B + 1 / (Mm - B))
    mc = d.loc[d.gain, 'mc_delta'].mean() - d.loc[~d.gain, 'mc_delta'].mean()
    hmc = d.loc[d.gain, 'hmc_delta'].mean() - d.loc[~d.gain, 'hmc_delta'].mean()
    row = dict(estimate=name, gain_joint=A, gain_n=N, rest_joint=B, rest_n=Mm, odds=np.exp(lor), lo=np.exp(lor - 1.96 * se), hi=np.exp(lor + 1.96 * se),
               mc_contrast=mc, hmc_contrast=hmc, n_universe=len(d))
    print(f"{name:55s} {A}/{N} vs {B}/{Mm}  OR {row['odds']:.3f} [{row['lo']:.2f},{row['hi']:.2f}]  5mCG {mc:+.3f} 5hmCG {hmc:+.3f}")
    return row

feb = peaks(f'{M}/peaks/mecp2/MeCP2_annotated.txt')
aug = peaks('/data2/codex/research/reviews/opus_audit/gst_runs/results/aug_table_chipseeker_annotated.tsv.gz')
print('peaks after autosome+blacklist: feb', len(feb), 'aug', len(aug))
rows = []
for rule in ['assigned', 'overlap']:
    gf, ga = labels(feb, rule), labels(aug, rule)
    rows.append(summarize(f'{rule}: Feb', gf))
    rows.append(summarize(f'{rule}: Aug', ga))
    rows.append(summarize(f'{rule}: Feb restricted to Aug universe', gf, set(ga.index)))
    rows.append(summarize(f'{rule}: Aug restricted to Feb universe', ga, set(gf.index)))
    common = set(ga.index) & set(gf.index)
    print(f'   {rule}: universe sizes Feb {len(gf)} Aug {len(ga)} common {len(common)}; Aug-only genes {len(set(ga.index)-set(gf.index))}')
    # Decompose log OR drop: Feb full -> Feb on Aug universe (universe) -> Aug on Aug universe (definition)
    l = [np.log(r['odds']) for r in rows[-4:-1]]
    print(f'   {rule}: log OR Feb {l[0]:.3f}, Feb|Aug-universe {l[2]:.3f}, Aug {l[1]:.3f}; universe share of drop {(l[0]-l[2])/(l[0]-l[1]):.2f}')
pd.DataFrame(rows).to_csv('/data2/codex/research/reviews/opus_audit/gst_runs/verify/results/v_g3_local.tsv', sep='\t', index=False)
