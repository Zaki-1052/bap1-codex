# research/reviews/opus_audit/gst_runs/code/local_gst.py
"""Astra's local GST gene-body comparison (OR 2.36 / stratified 2.13) with a
swappable GST table.

Re-implements reviews/final/coordinates/finalize.py:gst() without writing into
Astra's folders: the same eligible gene universe (eligibility_analyzed.tsv.gz,
15,348 autosomal genes), the same restored GENCODE intervals and joint DNA
calls (coordinates/gene_equivalence.tsv.gz, `new_joint`), the same blacklists
(code/core/common.blacklists), the same local rule (a peak annotated to the
gene SYMBOL that overlaps the gene interval and touches no blacklist), the
same estimator (legacy_gene_eligibility.estimands) and chromosome-deletion
intervals. Only the GST peak table changes.
Gate: with the lab Feb table it must return 298/574 vs 4,397/13,989 and the
stratified 289/558 vs 3,762/11,197.
Usage: python local_gst.py <label> <gst table> [restrict-genes file]
Output: results/local_gst_<label>.tsv (and stdout).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t

R = Path('/data2/codex/research')
sys.path.insert(0, str(R / 'code/core'))
sys.path.insert(0, str(R / 'reviews/final'))
from common import blacklists, overlap_mask, AUTO  # noqa: E402
import legacy_gene_eligibility as check  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
COORD = R / 'reviews/final/coordinates'


def universe():
    a = pd.read_csv(R / 'reviews/final/eligibility_analyzed.tsv.gz', sep='\t', quoting=3)
    b = pd.read_csv(COORD / 'gene_equivalence.tsv.gz', sep='\t', quoting=3)
    names = b[['name', 'chrom', 'start', 'end', 'exclusive_end', 'new_joint', 'mc_delta', 'hmc_delta', 'modc_delta', 'source_idx']]
    z = a.drop(columns=['mc_delta', 'hmc_delta', 'modc_delta', 'edge_opposed']).merge(
        names.rename(columns={'name': 'gene'}), on=check.KEY, validate='1:1')
    assert len(z) == len(a) and z.gene.is_unique
    z['end'] = z.exclusive_end
    z['width_bp'] = z.end - z.start
    d = pd.read_csv(COORD / 'adult_genes.tsv.gz', sep='\t', low_memory=False)
    z['corrected_sites'] = z.source_idx.map(d[d.archived].set_index('source_idx').corrected_sites)
    return z


def local_flags(z, peak):
    peak = peak[peak.seqnames.isin(AUTO) & peak.SYMBOL.isin(z.gene)].copy().reset_index(drop=True)
    d = z.set_index('gene').loc[peak.SYMBOL].reset_index()
    clean = (peak.seqnames.values == d.chrom.values) & (peak.start.values <= d.end.values) & (peak.end.values > d.start.values)
    for mask in blacklists().values():
        clean &= ~overlap_mask(peak.rename(columns={'seqnames': 'chrom'}).assign(start=peak.start - 1), mask)
    n_local = peak[clean].groupby('SYMBOL').size().reindex(z.gene, fill_value=0).to_numpy()
    gain = z.gene.isin(peak.SYMBOL[clean & (peak.FDR < .05) & (peak.Fold > 0)]).to_numpy()
    return n_local, gain


def estimates(q, label):
    rows = []
    for method in [[], ['n_local_clean', 'width_bp', 'num_contexts'], ['n_local_clean', 'width_bp', 'corrected_sites']]:
        def values(part):
            return check.estimands(part, 'gain_local', 'new_joint', method)
        vals = values(q)
        minus = np.stack([values(q[q.chrom != c]) for c in AUTO])
        hw = t.ppf(.975, 18) * np.sqrt(18) * minus.std(0)
        a, n, b, m = vals[:4].astype(int)
        rows.append(dict(table=label, method='+'.join(method) or 'all', n_bins=int(vals[8]), gain_joint=a, gain_n=n,
                         rest_joint=b, rest_n=m, percent_gain=vals[4], percent_rest=vals[5], difference=vals[6],
                         low=vals[6] - hw[6], high=vals[6] + hw[6], odds=np.exp(vals[7]),
                         odds_low=np.exp(vals[7] - hw[7]), odds_high=np.exp(vals[7] + hw[7])))
    # Unthresholded DNA contrasts (gain minus rest) as in gst.md.
    for mark in ['mc_delta', 'hmc_delta', 'modc_delta']:
        def gap(part):
            return part.loc[part.gain_local, mark].mean() - part.loc[~part.gain_local, mark].mean()
        g = gap(q)
        minus = np.array([gap(q[q.chrom != c]) for c in AUTO])
        hw = t.ppf(.975, 18) * np.sqrt(18) * minus.std()
        rows.append(dict(table=label, method=f'mean {mark} gain minus rest', difference=g, low=g - hw, high=g + hw,
                         gain_n=int(q.gain_local.sum()), rest_n=int((~q.gain_local).sum())))
    return rows


def main():
    label, path = sys.argv[1], sys.argv[2]
    restrict = sys.argv[3] if len(sys.argv) > 3 else None
    z = universe()
    peak = pd.read_csv(path, sep='\t', quoting=3, low_memory=False)
    peak['seqnames'] = peak.seqnames.astype(str)
    n_local, gain = local_flags(z, peak)
    z['n_local_clean'] = n_local
    z['gain_local'] = gain
    q = z[z.n_local_clean > 0].copy()
    if restrict:
        keep = set(Path(restrict).read_text().split())
        before = len(q)
        q = q[q.gene.isin(keep)].copy()
        print('restricted local universe from', before, 'to', len(q))
    assert q.corrected_sites.gt(0).all()
    print(label, 'eligible genes', len(z), 'with >=1 local clean GST peak', len(q), 'gain', int(q.gain_local.sum()))
    out = pd.DataFrame(estimates(q, label))
    print(out.round(4).to_string(index=False))
    out.to_csv(HERE / 'results' / f'local_gst_{label}.tsv', sep='\t', index=False)
    q[['gene', 'chrom', 'start', 'end', 'n_local_clean', 'gain_local', 'new_joint']].to_csv(
        Path('/data2/codex/work/scratch/opus_audit/gst_runs') / f'local_genes_{label}.tsv.gz', sep='\t', index=False)


if __name__ == '__main__':
    main()
