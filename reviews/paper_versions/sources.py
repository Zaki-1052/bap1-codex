# reviews/paper_versions/sources.py
"""Compare structural input coordinates with the adult reference tables."""
from collections import Counter
from pathlib import Path
import argparse
import bioframe as bf
import pandas as pd


C = ['chrom', 'start', 'end']
AUTOSOMES = [f'chr{i}' for i in range(1, 20)]


def bed(path):
    d = pd.read_csv(path, sep='\t', usecols=[0, 1, 2], names=C, header=None)
    return d[d.chrom.isin(AUTOSOMES)].reset_index(drop=True)


def records(d):
    return Counter(d[C].itertuples(index=False, name=None))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path('/data2/rs_256'))
    parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    print('pandas', pd.__version__, 'bioframe', bf.__version__)
    paper, runs = args.root/'hic/cool/paper', args.root/'workdir/overlap/runs'
    dec = runs/'261206_TAD_chr1chr2_fix/beds'
    nov = runs/'261101_HM_in_loops/beds'
    octo = runs/'261026_loops_diffhic3x3/beds'
    mask = bed(paper/'reference/masks/mm10_permutation_mask.bed')
    results = []
    shared = []
    for a, b in [(dec, nov), (dec, octo), (nov, octo)]:
        for p in sorted(a.glob('*.bed')):
            q = b/p.name
            if q.exists():
                shared.append(dict(run_a=a.parent.name, run_b=b.parent.name, name=p.name,
                                   same_bytes=p.read_bytes()==q.read_bytes(),
                                   same_intervals=records(bed(p))==records(bed(q))))
    pd.DataFrame(shared).to_csv(args.out/'shared_beds.tsv', sep='\t', index=False)

    def check(folder, name, source, merged=False):
        given = bed(folder/f'{name}.bed')
        expected = bf.merge(source[C], min_dist=0) if merged else source
        filtered = len(given) if name.startswith('TAD') else sum(bf.count_overlaps(given, mask)['count']==0)
        results.append(dict(run=folder.parent.name, name=name, raw_inputs=len(source),
                            expected_rows=len(expected), staged_rows=len(given), retained_rows=filtered,
                            only_expected=sum((records(expected)-records(given)).values()),
                            only_staged=sum((records(given)-records(expected)).values())))

    tab = pd.read_csv(paper/'Figure1_domain_remodeling/results/f1_tad_pc1.csv').rename(columns={'seqnames':'chrom'})
    original = pd.read_csv(paper/'Figure1_domain_remodeling/results/LIVE_tad_inclusion_volcano.csv').rename(columns={'seqnames':'chrom'})
    assert Counter(tab[C+['category']].itertuples(index=False, name=None)) == Counter(original[C+['category']].itertuples(index=False, name=None))
    for status in ['all', 'up', 'down', 'invariant']:
        check(dec, 'TAD_'+status, tab if status == 'all' else tab[tab.category==status])
    tab = pd.read_csv(paper/'Figure2_active_cis_loops/results/F2A_loop_volcano.csv')
    ref = pd.read_csv(paper/'reference/loops/diffhic_3x3_loops_adult_annotated.tsv', sep='\t', usecols=list(tab))
    pd.testing.assert_frame_equal(tab, ref[tab.columns])
    for status, value in [('all',None), ('up','up_in_mutant'), ('down','down_in_mutant'), ('invariant','non_significant')]:
        sub = tab if value is None else tab[tab.direction == value]
        ends = [sub[[f'chr{i}', f'start{i}', f'end{i}']].set_axis(C, axis=1) for i in [1,2]]
        check(octo, 'loops_'+status, pd.concat(ends, ignore_index=True), merged=True)
    h = pd.read_csv(paper/'reference/homer/adult_compartments.txt', sep='\t', usecols=[1,2,3,19,20,21,22,23,24,25,27])
    h = h.rename(columns={'seqnames':'chrom'})
    h = h[h.chrom.isin(AUTOSOMES)]
    ctrl = h.iloc[:,3:6].mean(axis=1)
    mut = h.iloc[:,6:9].mean(axis=1)
    sig = h['p.adj'] < .05
    for label, selected in [('A_cmpt', ctrl>0), ('B_cmpt', ctrl<0),
                            ('PC1_up', sig & (h.Difference>0)), ('PC1_down', sig & (h.Difference<0))]:
        check(dec,label,h[selected],merged=True)
        if label.startswith('PC1'):
            print(label,'sign flips among pre-merge bins',sum(selected & (ctrl*mut<0)),'/',sum(selected))
    for mark in ['ATAC','K119ub','K27me3','K27ac']:
        name = mark+'_consensus'
        check(dec, name, bed(paper/f'reference/peaks/consensus/Epi/{name}.bed'))
    t = pd.DataFrame(results)
    print(t.to_string(index=False))
    t.to_csv(args.out/'structural_inputs.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()
