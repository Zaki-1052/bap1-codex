# research/reviews/opus_audit/gst_runs/code/identity.py
"""Assign each DiffBind count column to a BAM, and infer the Feb table's libraries.

1. Aug and age tables carry per-sample normalized counts. For each column and
   each of the 30 BAMs, compute the SD of log(normalized / raw) over sampled
   regions with raw >= 10 in that BAM. The source BAM gives the smallest SD.
   The median ratio is the column's normalization factor.
2. Check how DiffBind formed Conc_ctrl/Conc_mut on the Aug table from the
   normalized columns (log2 of group means), and how the factors relate to BAM
   library sizes.
3. Feb table has no per-sample columns. Rebuild Conc_mut - Conc_ctrl from raw
   counts under candidate library sets and full-library-size normalization;
   the set with the best agreement (correlation, mean abs error) is reported.
Inputs: results/region_counts.tsv.gz, results/bam_libsizes.tsv, lab tables.
Outputs: results/identity_columns.tsv, results/feb_candidates.tsv.
"""
from pathlib import Path
import time
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
RES = HERE / 'results'
DPA = Path('/data2/rs_256/workdir/DPA/MeCP2')
NORM = {
    'aug': DPA / '260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_normalized_counts.csv',
    'agectrl': DPA / 'MeCP2_ctrl_adultvsyoung/MeCP2_ctrl_adultvsyoung_normalized_counts.csv',
    'agemut': DPA / 'MeCP2_mut_adultvsyoung/MeCP2_mut_adultvsyoung_normalized_counts.csv',
}
RESULTS = {
    'feb': Path('/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt'),
    'aug': DPA / '260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt',
    'agectrl': DPA / 'MeCP2_ctrl_adultvsyoung/MeCP2_ctrl_adultvsyoung_diffbind_results.txt',
    'agemut': DPA / 'MeCP2_mut_adultvsyoung/MeCP2_mut_adultvsyoung_diffbind_results.txt',
}
KEY = ['seqnames', 'start', 'end']


def short(b):
    p = b.split('_')
    return f'{p[0]}_{p[1]}_{p[2]}_{p[5]}_{p[6]}'  # run_index_n_age_sample


def main():
    print(time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()), 'start')
    rc = pd.read_csv(RES / 'region_counts.tsv.gz', sep='\t')
    bams = [c for c in rc.columns if c.endswith('.bam')]
    lib = pd.read_csv(RES / 'bam_libsizes.tsv', sep='\t').set_index('bam')
    rows = []
    for table, path in NORM.items():
        sub = rc[rc.table == table].reset_index(drop=True)
        cols = pd.read_csv(path, nrows=0).columns.tolist()
        samples = [c for c in cols if c not in ['', 'Unnamed: 0', 'seqnames', 'start', 'end', 'width', 'strand']]
        n = pd.read_csv(path, usecols=KEY + samples)
        m = sub.merge(n, on=KEY, how='left', validate='1:1')
        assert m[samples].notna().all().all(), table
        for s in samples:
            sds = {}
            meds = {}
            for b in bams:
                ok = (m[b] >= 10) & (m[s] > 0)
                r = np.log2(m.loc[ok, s] / m.loc[ok, b])
                sds[b] = r.std()
                meds[b] = np.median(2 ** r)
            order = sorted(sds, key=sds.get)
            best, second = order[0], order[1]
            rows.append(dict(table=table, column=s, best_bam=short(best), sd_log2_best=sds[best],
                             second_bam=short(second), sd_log2_second=sds[second],
                             factor_norm_over_raw=meds[best],
                             bam_mapped_reads=lib.loc[best, 'mapped_reads_idxstats']))
            print(rows[-1], flush=True)
    ident = pd.DataFrame(rows)
    # Library-size check: factor * libsize should be constant within a table if
    # DiffBind used full library size normalization.
    ident['factor_x_libsize'] = ident.factor_norm_over_raw * ident.bam_mapped_reads
    for t, g in ident.groupby('table'):
        cv = g.factor_x_libsize.std() / g.factor_x_libsize.mean()
        print(t, 'CV of factor*mapped_reads', round(cv, 4), 'mean libsize of set', g.bam_mapped_reads.mean(),
              'mean factor*libsize', g.factor_x_libsize.mean())
    ident.to_csv(RES / 'identity_columns.tsv', sep='\t', index=False)

    # 2. How Conc relates to normalized columns on Aug.
    aug = pd.read_csv(RESULTS['aug'], sep='\t')
    n = pd.read_csv(NORM['aug'])
    m = aug.merge(n, on=KEY, how='inner', validate='1:1')
    ctrl = [c for c in n.columns if 'ctrl' in c]
    mut = [c for c in n.columns if 'mut' in c]
    for label, f in [('log2(mean)', lambda x: np.log2(x.mean(1))), ('log2(mean+1)', lambda x: np.log2(x.mean(1) + 1)),
                     ('mean(log2(x+1))', lambda x: np.log2(x + 1).mean(1))]:
        dc = f(m[ctrl]) - m.Conc_ctrl
        dm = f(m[mut]) - m.Conc_mut
        print('Aug Conc check', label, 'ctrl maxabs', float(dc.abs().max()), 'mut maxabs', float(dm.abs().max()))

    # 3. Feb candidates.
    feb_s = rc[rc.table == 'feb'].reset_index(drop=True)
    feb = pd.read_csv(RESULTS['feb'], sep='\t', usecols=KEY + ['Conc', 'Conc_ctrl', 'Conc_mut', 'Fold'])
    fm = feb_s.merge(feb, on=KEY, how='left', validate='1:1')
    assert fm.Conc.notna().all()
    def grp(prefixes, geno):
        return [b for b in bams if any(b.startswith(p) for p in prefixes) and f'_{geno}' in b]
    cands = {
        'all14 (250724 P90 2v2 + 250917 5v5)': ['250724', '250917'],
        '250917 5v5 only': ['250917'],
        '250724 P90 2v2 only': ['250724'],
        '250917 + 260404 adult (6v6)': ['250917', '260404_index_21', '260404_index_22'],
        'all adult 8v8 (250724+250917+260404 adult)': ['250724', '250917', '260404_index_21', '260404_index_22'],
    }
    out = []
    for label, pref in cands.items():
        c = grp(pref, 'ctrl'); u = grp(pref, 'mut')
        c = [b for b in c if 'P12' not in b and 'P13' not in b]
        u = [b for b in u if 'P12' not in b and 'P13' not in b]
        libs = lib.loc[c + u, 'mapped_reads_idxstats']
        fac = libs.mean() / libs
        norm = fm[c + u] * fac.values
        pc = np.log2(norm[c].mean(1)); pu = np.log2(norm[u].mean(1))
        ok = (fm[c + u].sum(1) >= 20)
        d_pred = (pu - pc)[ok]; d_obs = (fm.Conc_mut - fm.Conc_ctrl)[ok]
        conc_pred = np.log2(norm.mean(1))[ok]
        out.append(dict(candidate=label, n_ctrl=len(c), n_mut=len(u), n_regions=int(ok.sum()),
                        r_diff=np.corrcoef(d_pred, d_obs)[0, 1], mae_diff=float((d_pred - d_obs).abs().mean()),
                        median_err_diff=float((d_pred - d_obs).median()),
                        r_conc=np.corrcoef(conc_pred, fm.Conc[ok])[0, 1],
                        median_err_conc=float((conc_pred - fm.Conc[ok]).median()),
                        r_fold=np.corrcoef(d_pred, fm.Fold[ok])[0, 1]))
        print(out[-1], flush=True)
    pd.DataFrame(out).to_csv(RES / 'feb_candidates.tsv', sep='\t', index=False)
    print(time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()), 'done')


if __name__ == '__main__':
    main()
